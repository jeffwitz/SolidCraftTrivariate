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

## Additional face-graded level T (Gauss 4 and 6)

[Protocol](../../../docs/results/recipe-turn-thb-protocol.md). Keep the same
Python setup as above. The first run's exposed A/B lines cannot be used
for marking. This experiment takes the exact archived L2 levels. Neither
new FEM data nor the control solutions enter `graded.py`:
the same pressure law and isotropic constants are used by `elastic.py`.
The two archives of **stresses**, the plan and all scoring inputs are in
the checkout, so no access to the original FEM solver is needed to audit
the score. `--verify` uses the recorded numerical environment (including
NumPy and SciPy versions above); it compares the score structure exactly.

```bash
export T=$PWD/docs/results/recipe-turn-thb
python -m unittest -v test_field test_transfer test_graded test_turn_score
python "$D/turn_score.py" "$T" --verify
# Optional plots. The wall rendering uses VTK 9.1, Pillow, a usable OpenGL
# display and DejaVu Sans. No display is needed for either mechanical solve.
python "$D/turn_plot.py" "$T"
python "$D/turn_view.py" "$T"
```

Full recomputation (fresh directory, monitor peak RSS and abort at 15 GiB per
process; one solve at a time). The q4 process writes the plan; q6 must obtain
the same plan, and the audit also compares it to the archived mask. `jumps`
uses both sides of all original macro faces, with 3×3 Gauss per finest tile.

```bash
export B=$PWD/build/c5-turn-replay
mkdir "$B"
for q in 4 6; do python "$D/graded.py" "$B" "$q"; done
python "$D/jumps.py" "$B" Tq4 Tq6
cp "$T"/control.{json,npz} "$B"/
python "$D/turn_audit.py" "$B" Tq4 Tq6
python "$D/turn_score.py" "$B"
python "$D/turn_plot.py" "$B"
python "$D/turn_view.py" "$B"
```

For **independent reference regeneration**, substitute the following for
the `cp` line. It needs the external `opening-fit` directory (`P4.npy`,
`P5.npy`, `L4.msh`, `L5.msh`, `probes.npz`, `q8.json`) and `solidcore-replay`
(`0.001.sol`, `stresses.npz` from the direct 1 µm arm). Point `FIT`, `HOST`
and `NGPY` at those directories and the NGSolve 6.2.2608 Python interpreter
(NumPy 2.5.5) respectively. These original solver dumps are not part of this
checkout. The reader verifies their digests, including the original probe
positions needed to restore the enriched FEM space. It checks all four
original fields **before** evaluating the reserved ones. It does not
interpolate any tensor or solve a different FEM problem.

```bash
PYTHONPATH=$PYTHONPATH:$PWD/scripts:$PWD/tests/references:$PWD/scripts/experiments/crossed_localization \
  "$NGPY" "$D/reserve.py" "$B" "$FIT" "$HOST"
```

`control.npz` contains `xyz`, `P4`, `P5`, `q8`, `host` on C and D only.
`stresses.npz` contains `L2q6`, `Tq4`, `Tq6`, in A/B/C/D order. Axis 1 is
0.5/1 mm for A/B, 0.5/0.75 mm for C/D. Remaining axes are station, i, j.
`Tq6.npz` holds the final displacement coefficients and all local levels.
`turn_plot.py` also writes the descriptive, post-hoc two-end split on D;
it never selects or changes a station in the scoring code. Changing FEM
resolution, ROI, quadrature or topology requires a new protocol.
