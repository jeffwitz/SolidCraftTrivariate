#!/usr/bin/env bash
# Run from this directory. The explicit Python path supplies the external
# column_field and fem modules from CdC_calcul_pour_Astra.zip.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 - <<'PY'
from pathlib import Path
import hashlib, column_field, fem
for module, expected in (
    (column_field, "7b56c3ce2fc6939f6cccff1d1c4b37f1a02bd88cf3061c97a4694e167f081555"),
    (fem, "ca970b546519c7bbd9597a5d25e39ad5c3d5fb9b1c60095a2fdf955eb74348af"),
):
    assert hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest() == expected
PY
a=13_two_stacked_bosses
b=08_plate_boss_cut_by_step
if [[ $# == 1 ]]; then
    "$1" "../../../tests/regressions/material_cells/$a.export.json" "$a" --placed
    "$1" "../../../tests/regressions/placed_cells/$b.export.json" "$b" --placed
fi
for stem in "$a" "$b"; do
    for job in q2 tet5 tet2.5; do
        python3 run.py "$stem" "$job"
    done
done
for stem in "$a" "$b"; do
    python3 run.py "$stem" tet2
done
for stem in "$a" "$b"; do
    for job in c6 c4; do
        python3 run.py "$stem" "$job"
    done
done
python3 audit.py
