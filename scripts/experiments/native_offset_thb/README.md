# Native physical boundaries for the matched THB study

[Protocol](../../../docs/results/native-offset-thb-protocol.md) ·
[Results](../../../docs/results/native-offset-thb.md). One pinned claim
replay, **not** a generic feature parser, solver option or CAD operation.
No external mesh is needed to score the archived U FEM. Use the existing
[platen environment](../dirichlet_crossing/README.md) with SymPy 1.12,
Python 3.12, NumPy 2.5.5, SciPy 1.18.1 and LP64 MKL. From the repository
root in the activated environment with MKLROOT and its library path set:

```bash
set -eu
R=$PWD E=$PWD/scripts/experiments
N=$E/native_offset_thb
export PYTHONPATH=$N:$E/offset_thb:$E/dirichlet_crossing:$E/sketch_offset_crossing:$E/sketch_offset_space:$E/opening_bevel:$E:$R/scripts:$R/tests/references:$E/crossed_localization
export SCT_THB_DIRECT=mkl MKL_THREADING_LAYER=GNU MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cargo build --release --locked --offline
cd "$(mktemp -d)"
unzip -p "$R/docs/results/opening-bevel-fit/inputs.zip" feature.json > feature.json
"$R/target/release/solidcraft-trivariate" audit-native-feature feature.json native.step > audit.json
python3 "$N/chart_check.py"
for q in 6 9; do
  python3 "$N/native_run.py" assemble "$q"
  python3 "$N/wall_cut.py" "$q"
  for arm in bulk offset; do
    MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 "$N/native_run.py" "$arm" "$q"
  done
done
python3 "$N/evidence.py"
python3 "$N/surface_check.py"
python3 "$N/test_native.py" -v
```

Use a new directory per run. `metrics.json` includes both arms, geometrical
checks and the original gate booleans. `stresses.npz` uses the prior ordering
(A/B, half/one mm, station, tensor row, tensor column). `surface.json` is the
separate boundary-only check. Only `evidence.py` and tests need the reference
fields. To audit without solving, replace the loop and evidence step with
`cp "$R/docs/results/native-offset-thb/"{metrics.json,stresses.npz} .` in Bash.
The archived sketches still supply the analysis frame and **guide** geometry;
calling the original `offset_thb/extended.py` instead reproduces the earlier
surrogate study, not this one.
