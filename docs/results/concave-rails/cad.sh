#!/usr/bin/env bash
# Build the independent Rust replay adapter in a private target directory.
set -euo pipefail
cd "$(dirname "$0")"
: "${FC:?set FC to FreeCAD Python}"
: "${ROOT:=$(git rev-parse --show-toplevel)}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT/target}"
cargo build --manifest-path "$ROOT/Cargo.toml" --locked --offline --profile iter --lib
lib="$CARGO_TARGET_DIR/iter"
rustc --edition=2021 -L "dependency=$lib/deps" --extern "solidcraft_trivariate=$lib/libsolidcraft_trivariate.rlib" validate.rs -o "$lib/validate-rails"
"${P:-python3}" geometry.py
"$lib/validate-rails" step-sharp step pocket-sharp pocket end-sharp end | tee native.log
cp controls/boss.body.json boss.body.json
"$lib/validate-rails" boss | tee -a native.log
"$lib/validate-rails" controls/slot-R1 controls/slot-R2 controls/slot-R3
"${SYM:-python3}" regular.py | tee regular.log
"$FC" occ.py | tee occ.log
