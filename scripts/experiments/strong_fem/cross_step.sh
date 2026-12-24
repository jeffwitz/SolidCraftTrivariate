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
for cmd in check control; do
    rustc --edition 2021 "$src/$cmd.rs" --extern solidcraft_trivariate="$out/target/iter/libsolidcraft_trivariate.rlib" -L dependency="$out/target/iter/deps" -o "$cmd"
done
python3 "$src/cross_body.py" diameter chord
for k in diameter chord; do
    ./check "$k"
    ./control "$k" | tee "$k.controls"
    grep -Eq "^$k \{\"Regular\": [0-9]+\}$" "$k.controls"
    "$fc" "$src/material.py" "$k"
done
export PYTHONPATH="$src"
python3 -m unittest test_cross_step
for k in diameter chord; do
    python3 "$src/fem.py" "$k:level"
    for n in 2 3 4; do
        python3 -c 'from level_run import run; import sys; run(sys.argv[1],int(sys.argv[2]),False,8)' "$k" "$n"
    done
    python3 -c 'from level_run import run; import sys; run(sys.argv[1],4,False,12)' "$k"
    python3 -c 'from level_run import run; import sys; run(sys.argv[1],4,True,8)' "$k"
done
python3 "$src/cross_report.py"
python3 "$src/cross_plot.py"
python3 "$src/fem.py" chord:reference
python3 "$src/cross_report.py" --supplement
