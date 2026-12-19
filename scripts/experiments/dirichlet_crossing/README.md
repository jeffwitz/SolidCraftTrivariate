# Displacement control, research replay

[Protocol](../../../docs/results/dirichlet-crossing-protocol.md) ·
[Report](../../../docs/results/dirichlet-crossing.md). No host operation or
new mechanical job format. Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1,
Matplotlib 3.11.2, NGSolve 6.2.2608 and LP64 MKL.

Use the [previous crossing environment](../sketch_offset_crossing/README.md)
and keep its work directory as `$PREV` including both unrestricted matrices,
load integrals and pressure solutions. `$A` is the [opening-bevel FEM work
directory](../opening_bevel/README.md) with the archived L5.msh and matching
P5.npy (for independent surface check). Never pair another mesh with those
coefficients. The probes must be the ones from the verified original zip.
From the repository root with the Python environment activated:

```bash
set -eu
R=$PWD E=$PWD/scripts/experiments
T=$E/dirichlet_crossing
export PYTHONPATH=$T:$E/sketch_offset_crossing:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export SCT_THB_DIRECT=mkl MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
ruff check "$T"
cd "$(mktemp -d)"
ln -s "$A/L5.msh" "$A/probes.npz" .
grep -E 'L5.msh|probes.npz' "$R/docs/results/opening-bevel-fit/inputs.sha256" | sha256sum -c -
python3 "$T/run_rings.py"
python3 "$T/ring_oracle.py"
MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$T/platen_fem.py"
python3 "$T/trace_check.py" "$A"
python3 "$T/control.py" "$PREV"
python3 "$T/score.py"
python3 "$T/test_control.py" -v
python3 "$T/plots.py"
```

The FEM factorization needs substantial memory. The pressure P5 energy and
area set a common scalar target. `trace_check` is independent of that formula.
`score` checks the Schur solution against all old pressure tensors after
rescaling back to each space's own mean. The archived `stresses.npz` stores
the new platen oracle (`Uref`) and eight fields; the mean oracle remains
`P5` in opening-bevel-fit. `test_control.py` can also run from the archived
output directory without new FEM solves. `ring_oracle.py` re-evaluates the
12 vector solutions stored in `rings.npz` using their `raw.json` records.
