#!/usr/bin/env bash
# Run with the Solver venv active. Pass a new directory and FreeCAD Python.
set -euo pipefail
out=$(realpath -m "$1")
fc=$(realpath "$2")
src=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "$src/../../..")
mkdir "$out"
cd "$out"
export PYTHONPATH="$src" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
python3 -c 'import sys; sys.exit(int(not __debug__))'
cargo build --offline --locked --profile iter --lib --manifest-path "$repo/Cargo.toml" --target-dir "$out/target"
for cmd in check control; do
    rustc --edition 2021 "$src/$cmd.rs" --extern solidcraft_trivariate="$out/target/iter/libsolidcraft_trivariate.rlib" -L dependency="$out/target/iter/deps" -o "$cmd"
done
python3 -m unittest test_closed_spline test_cross_step test_level_faces test_loaded_corner test_leaves
mapfile -t cases < <(python3 -c 'from spline_cases import CASES; print(*CASES, sep="\n")')
for k in "${cases[@]}"; do
    python3 "$src/spline_body.py" "$k"
    ./check "$k"
    ./control "$k" | tee "$k.controls"
    grep -Eq "^$k \{\"Regular\": [0-9]+\}$" "$k.controls"
    "$fc" "$src/material.py" "$k"
    python3 -c 'import sys; from spline_report import geometry; print(geometry(sys.argv[1]))' "$k"
    python3 "$src/fem.py" "$k:level"
    python3 "$src/spline_run.py" "$k"
done
python3 "$src/spline_face.py"
python3 "$src/fem.py" rim-concave-inside:reference
python3 "$src/spline_report.py"
python3 "$src/spline_plot.py"
