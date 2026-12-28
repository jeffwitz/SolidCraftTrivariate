# Reproducing the local tests

Use Python with assertions enabled and the solver and host environments
from the [first comparison](../strong-coupling-fem/README.md).
The [experiment sources](../../../scripts/experiments/strong_fem)
are offline tools. The independently written implementation does not
import the supplied prototype.

## From the review archive

In a fresh extraction with the solver environment active, run

```sh
export PYTHONPATH=$PWD/scripts/experiments/strong_fem
python3 -m unittest -v test_leaves
python3 "$PYTHONPATH/leaf_report.py"
python3 "$PYTHONPATH/leaf_plot.py"
python3 "$PYTHONPATH/leaf_corners.py"
python3 visual.py
```

Compare fields.csv, sensitivity.csv, corners.csv and grids.svg with
the copies under docs/results/local-leaves. Open local.html offline.
To repeat the IGA solves on the archived native inputs, run

```sh
python3 "$PYTHONPATH/leaves.py" M5 M4 bounded M M6
```

## From the source checkout

Set freecad_python to the absolute interpreter path for FreeCAD and
Part. Use a fresh output directory. The following stages regenerate
M4 and M5, then M and M6 using the same offline tools. The recorded
study reused prior results for M, M4 and M5. Independent remeshing
and solver ordering can change the last digits.

```bash
set -euo pipefail
src="$PWD/scripts/experiments/strong_fem"
out=/tmp/solidcraft-leaf-replay
bash "$src/independent.sh" "$out" "$freecad_python"
cd "$out"
export PYTHONPATH="$src" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
for k in M M6; do
    python3 "$src/parts.py" "$k"
    ./extract "$k"
    python3 "$src/join.py" "$k"
    ./check "$k"
    ./control "$k" | tee "$k.controls"
    grep -Eq "^$k \{\"Regular\": [0-9]+\}$" "$k.controls"
    python3 "$src/incidence.py" "$k"
    "$freecad_python" "$src/material.py" "$k"
done
python3 "$src/fem.py" M:probes M:final M6:local
python3 -c 'from cycle import run; run("M",6,3,"transfer",8)'
python3 "$src/leaves.py" M5 M4 bounded M M6
python3 "$src/leaf_report.py" --without-replays
python3 "$src/leaf_plot.py"
python3 "$src/leaf_corners.py"
```

## Optional supplied prototype

The full fields table includes seven regenerated prototype runs. The
private input archive is identified in the [protocol](protocol.md).
For the additional reproduction check, place its reviewed
raffinement_local folder under the output directory, including
the six supplied local result files. Commands used for these rows follow.

```bash
export STRONG_FEM="$src"
for args in 'M5 transfer 6 2' 'M5 transfer 6 1' 'M5 transfer 6 0.5' \
            'M5 graded 6 2' 'M5 transfer 6 1 5' 'M4 transfer 6 2' 'M4 transfer 6 1'
do
    python3 raffinement_local/run_local.py $args
done
python3 "$src/leaf_report.py"
```

Only the comparison to those six original files regenerates replay.csv.
The separate corpus diagnostic used the supplied closure_check.py in
the scripts directory of a disposable copy of the owner's corpus.
