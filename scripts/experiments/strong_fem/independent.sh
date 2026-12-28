#!/usr/bin/env bash
# From the repository with the Solver venv active. Pass a new directory and FreeCAD Python.
set -euo pipefail
out=$(realpath -m "$1")
fc=$(realpath "$2")
src=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "$src/../../..")
mkdir "$out"
cd "$out"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
cargo build --offline --locked --profile iter --lib --manifest-path "$repo/Cargo.toml" --target-dir "$out/target"
for cmd in extract check control; do
    rustc --edition 2021 "$src/$cmd.rs" --extern solidcraft_trivariate="$out/target/iter/libsolidcraft_trivariate.rlib" -L dependency="$out/target/iter/deps" -o "$cmd"
done
for k in M4 M5; do
    python3 "$src/parts.py" "$k"
    ./extract "$k"
    python3 "$src/join.py" "$k"
    ./check "$k"
    ./control "$k" | tee "$k.controls"
    grep -Eq "^$k \{\"Regular\": [0-9]+\}$" "$k.controls"
    python3 "$src/incidence.py" "$k"
    "$fc" "$src/material.py" "$k"
    python3 "$src/fem.py" "$k:independent"
    python3 "$src/independent.py" "$k"
done
python3 "$src/independent.py" report M4 M5
python3 "$src/fem.py" M5:short
PYTHONPATH="$src" python3 -c 'from cycle import run; run("M5",6,3,"short",8,True)'
python3 "$src/short_wall.py"
