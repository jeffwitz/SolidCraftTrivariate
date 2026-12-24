#!/usr/bin/env bash
# Supply the original strong coupling archive or the contracting study archive.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
archive=$(realpath "$1")
mkdir "$2"
cd "$2"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
for k in M M3; do
    unzip -q "$archive" "$k.step" "$k.tiles.json" "$k.native.json" "$k.material.json"
    python3 "$src/incidence.py" "$k"
    python3 "$src/fem.py" "$k:cycle"
    python3 "$src/cycle.py" "$k"
done
python3 "$src/cycle_report.py" M M3
python3 "$src/fem.py" M:probes
python3 "$src/cycle_report.py" extra
python3 "$src/fem.py" M:final
PYTHONPATH="$src" python3 -c 'from cycle import run; run("M",8,3,"uniform",8)'
python3 "$src/cycle_controls.py"
