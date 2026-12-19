# Full load, paired spline fields on direct sketch CSG

[Protocol](../../../docs/results/sketch-offset-crossing-protocol.md) ·
[Results](../../../docs/results/sketch-offset-crossing.md). Research scripts
for one known history, not a general B-rep validator or a host operation.
No external CAD file, legacy volumetric cells, STEP mesher or prior field
needed to solve. `score_pair` uses the independent archived STEP reference.

Tested with Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2,
LP64 MKL from the opening-bevel environment. In that activated environment
with `MKLROOT` pointing to the installation prefix, from the checkout:

```bash
set -eu
R=$PWD
E=$R/scripts/experiments
Q=$E/sketch_offset_crossing
export PYTHONPATH=$Q:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export SCT_THB_DIRECT=mkl MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ruff check "$Q"
cd "$(mktemp -d)"
python3 "$Q/core.py" 6 9
python3 "$Q/test_pair.py" -v
python3 "$Q/solve_pair.py"
python3 "$Q/solve_pair.py" offset
python3 "$Q/score_pair.py"
python3 "$Q/clamp.py"
python3 "$Q/readback.py"
python3 "$Q/plot_pair.py"
```

`core` builds the common unrestrained matrix and top load integrals; the
patch test also uses them. `solve_pair` writes actual vectors, loads,
residuals and energies. `score_pair` reads the four vectors to produce
metrics and raw tensors, without stress recovery. `clamp` separately checks
the bottom reaction excluding suppressed supports. `readback` needs only
NumPy and can also be run in the archived output directory; `plot_pair`
uses the sketch to locate its joins. Plot abscissae are accumulated chord
length along the ordered stations, wrapped at each end for display only.
