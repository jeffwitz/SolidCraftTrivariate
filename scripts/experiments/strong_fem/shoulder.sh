#!/usr/bin/env bash
# Run with the previous archive or the new archive, and a fresh output directory.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
archive=$(realpath "$1")
mkdir "$2"
cd "$2"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
for k in B2 B; do
    unzip -q "$archive" "$k.step" "$k.tiles.json" "$k.matched.json" "$k.material.json"
    python3 "$src/fem.py" "$k:shoulder" "$k:wall"
    python3 "$src/shoulder.py" "$k"
done
python3 "$src/shoulder_report.py" B2 B
