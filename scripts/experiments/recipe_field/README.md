# C5-P fitted THB offline replay

[Scope and interpretation](../../../docs/results/recipe-field.md) ·
[locked protocol](../../../docs/results/recipe-field-protocol.md). No desktop,
STEP or native solver invocation. The immutable input is the audited **after**
stream, not a regeneration from a screenshot or from the FEM. Recheck J3-R
first for an untrusted file: `space.load()` requires the archived digest and
uses exact corner incidence **after** the full homogeneous face audit.

Python 3.12.3, NumPy 2.4.4, SciPy 1.17.1, Matplotlib 3.10.9 (plots),
MKL 2026.2.2 LP64 PARDISO (`libmkl_rt.so.3`, not redistributed). Use a
64-bit Linux shell with assertions enabled and a fresh output directory.
Set `MKLROOT` to the installed prefix containing `lib/`. From the repository:

```bash
set -eu
export D=$PWD/scripts/experiments/recipe_field R=$PWD/docs/results/recipe-field
export PYTHONPATH=$PWD:$PWD/scripts/experiments/recipe_hex:$PWD/scripts/experiments:$D
export LD_LIBRARY_PATH=$MKLROOT/lib:${LD_LIBRARY_PATH:-}
export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python -m unittest -v test_field test_transfer
# Quick archived tensor check and profile graphic, no factorization:
python "$D/plot.py" "$R"
export A=$PWD/build/c5-field-replay
mkdir -p "$A"
cp "$R/solidcore.json" "$A/"
python "$D/elastic.py" 0 4 "$A"
python "$D/elastic.py" 1 4 "$A"
python "$D/jumps.py" "$A" L0q4 L1q4
python "$D/elastic.py" 0 6 "$A"
for q in 4 6; do python "$D/elastic.py" 2 "$q" "$A"; done
python "$D/jumps.py" "$A" L0q6 L2q4 L2q6
python "$D/nesting.py" "$A"
python "$D/readout.py" "$A" L0q4 L1q4 L0q6 L2q4 L2q6
python "$D/compare.py" "$A"
python "$D/plot.py" "$A"
```

Never derive L2 from a different indicator. `jumps.py` creates that input
only for `L1q4`. Compare `metrics.json` including both *failed* benchmark
conditions, not byte identity of timers, PARDISO roundoff or sign of a tie.
`nesting.py` checks the levels against the archived selection and replays
the worst jump; it does not use any FEM result. `compare.py` checks the
source hashes, stress invariants using principal values, and both
quadratures. Read the verdict fields; successful execution is **not** a
scientific pass. `L2q6.npz` stores the actual final coefficient array `u`
and one integer level per input hex, usable with `jumps.recover(load(), path)`.
The tensor index order is `[line A/B, offset 0.5/1 mm, station, i, j]`.
Raw FEM positions and tensor references live in `opening-bevel-fit/stresses.npz`.
