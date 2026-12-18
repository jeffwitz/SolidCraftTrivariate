#!/usr/bin/env bash
# Isolated diagnostic over the same source histories as the residual audit.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
cd "$root"
here="$root/scripts/experiments/independent_rails"
prior="$root/scripts/experiments/residual_sweep"
base=396cdb5c5ad50be9b5973c0675e23d056a2aef9a
: "${1:?supply a fresh output directory}"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(realpath "$1")
mkdir "$out/tree"
git archive "$base" src Cargo.toml Cargo.lock | tar -xf - -C "$out/tree"
git show "$base:docs/results/crossed-localization/inputs.zip" > "$out/archive.zip"
unzip -p "$out/archive.zip" feature.json > "$out/cross.json"
cd "$out/tree"
python3 - <<'PY'
import json
from pathlib import Path
part = json.loads(Path('../cross.json').read_text())
assert len(part['edits']) == 2
part['edits'].pop()
Path('../plain.json').write_text(json.dumps(part))
PY
ln -s "$root/tests" tests
ln -s "$root/docs" docs
patch -p1 < "$prior/diagnostic.patch"
patch -p1 < "$here/diagnostic.patch"
cp "$here/bridge.rs" src/section_patches/transverse_profile/synchronized/mixed/post/compatible/
cp "$prior/probe.rs" src/probe.rs
mv src/lib.rs src/diagnose.rs
printf '\nmod probe;\nfn main(){probe::run().unwrap()}\n' >> src/diagnose.rs
printf '\n[[bin]]\nname="diagnose"\npath="src/diagnose.rs"\n' >> Cargo.toml
export CARGO_TARGET_DIR="$out/target"
CARGO_PROFILE_ITER_OPT_LEVEL=2 cargo build --profile iter --offline --locked --bin diagnose
cd "$out"
unset INTENT GRID PROJECT RETRY BRIDGE TANGENT INDEPENDENT COMPACT
case_run() {
    local name=$1 source=$2
    shift 2
    env RETRY=1 "$@" "$CARGO_TARGET_DIR/iter/diagnose" "$source.json" >"$name.data" 2>"$name.log"
}
case_run retry cross & first=$!
case_run bridge cross BRIDGE=1 INDEPENDENT=1 TANGENT=1 & second=$!
case_run retryplain plain & third=$!
case_run bridgeplain plain BRIDGE=1 INDEPENDENT=1 TANGENT=1 COMPACT=1
wait "$first"
wait "$second"
wait "$third"
for suffix in '' plain; do
    python3 -B "$here/verify.py" "$out" "retry$suffix" "bridge$suffix"
    python3 -B "$here/materialize.py" "$out" "bridge$suffix"
done
