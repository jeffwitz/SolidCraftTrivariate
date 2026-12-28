#!/usr/bin/env bash
# Run from the repository. Supply a new directory and FreeCAD's Python executable.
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
for cases in 'B S M' 'B2 S2 M2' M3; do
    read -ra keys <<<"$cases"
    if [[ $cases == M3 ]]; then
        python3 "$src/width.py"
    else
        python3 "$src/parts.py" "${keys[@]}"
        ./extract "${keys[@]}"
    fi
    python3 "$src/join.py" "${keys[@]}"
    ./check "${keys[@]}" | tee -a checks.log
    "$fc" "$src/material.py" "${keys[@]}"
    ./control "${keys[@]}" | tee -a controls.log
    python3 "$src/incidence.py" "${keys[@]}" | tee -a incidence.log
    python3 "$src/fem.py" "${keys[@]}"
    python3 "$src/iga.py" "${keys[@]}"
done
python3 "$src/fem.py" B:1.75 B2:1.75 S:1.6 S2:1.6 M:6 M2:6 M3:6
python3 "$src/iga.py" B:5:8 S:5:8 M:5:8 B2:5:8 S2:5:8 M2:5:8 M3:5:8
mkdir matched
for id in B S B2 S2 M2; do
    cp "$id.matched.json" "matched/$id.tiles.json"
done
(cd matched && python3 "$src/iga.py" S:1:8 S:2:8 B:1:8 B:2:8 B2:2:8 S2:2:8 M2:2:8 S:4:8 B:4:8 B2:4:8 S2:4:8 M2:4:8)
python3 "$src/summarize.py"
