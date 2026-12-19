# Combined opening benchmark — reproduction

This is the single known design of [the frozen trial](../../../docs/results/opening-bevel-fit-protocol.md).
Use a fresh output directory and the Python 3.12 environment of the
[crossed FEM study](../crossed_localization/README.md) (Gmsh 4.15.2, NGSolve
6.2.2608, MKL 2026.2.2, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2).
Set MKLROOT to its virtualenv. Use enough memory for a million-component
sparse direct solve. Run from repository root with a local Cargo cache.

```bash
set -eu
export R=$PWD D=$PWD/scripts/experiments/opening_bevel
export S=$PWD/scripts/experiments/crossed_localization
export C=$PWD/docs/results/opening-bevel-fit
export PYTHONPATH=$R/scripts:$R/scripts/experiments:$R/tests/references:$S
export PATH=$MKLROOT/bin:$PATH LD_LIBRARY_PATH=$MKLROOT/lib:${LD_LIBRARY_PATH:-}
export MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 MKL_NUM_THREADS=3
export SCT_THB_THREADS=3 SCT_THB_DIRECT=mkl RAYON_NUM_THREADS=4 SCT_THB_STENCIL=rust
export MPLBACKEND=Agg
export A=$(mktemp -d)
cargo build --release --locked --offline --bin solidcraft-trivariate
cargo build --release --locked --offline --example physical-grid-cells
cargo build --release --locked --offline --example solve_polynomial_native
lib=$R/target/release/deps
# Use the archive produced by this build in a clean target directory.
rustc --edition 2021 -L dependency=$lib --extern solidcraft_trivariate=$(ls "$lib"/libsolidcraft_trivariate-*.rlib) "$D/classes.rs" -o "$A/classes"
cd "$A"
unzip -q "$C/inputs.zip"
head -4 "$C/inputs.sha256" | sha256sum -c -
$R/target/release/solidcraft-trivariate audit-native-feature feature.json native.step > audit.json
./classes > classes.json
python3 "$D/material.py"
python3 "$D/test_check.py"
for opt in 'L4 0.38 3.55' 'L5 0.26 3.25'; do
  set -- $opt
  python3 "$S/mesh.py" "$@" > "$1.log" 2>&1
  python3 "$S/fem.py" P${1#L} > P${1#L}.log 2>&1
done
$R/target/release/examples/solve_polynomial_native feature.json job.json fitted.json --certified auto --h-level 0 --auto-continuity
ln -s fitted.json auto.json
for q in 6 8; do
  python3 "$R/scripts/experiments/affine_space.py" . "$q" --smooth --rails --matched
done
python3 "$D/run.py"
python3 "$D/check.py"
python3 "$D/distortion.py"
python3 "$D/plot.py"
```

The archived native inputs are the before/after companions, not newly edited
CAD models. `probes.npz` is the frozen previous probe file. **Only `xyz`** is
used for point locations (including FEM enrichment), never the old fields.
The two generated mesh digests and STEP digest are provenance, not portable
byte-equality gates. Never mix a new mesh with another mesh's solution.
The original FEM driver retains a coarse geometry sanity window around the
older dimensions. It cannot distinguish this small edit. Check the revision
and replay first, then compare against the **new** FEM, not that window.
`check.py` writes all six sets of raw 3x3 stresses and positions, and the
nested gate records. P4 and P5 name two mesh levels, not polynomial degrees.
`classes.rs` counts analytic categories; `distortion.py` is a sampling
diagnostic of two adjacent unit-span maps, not a condition estimate of K.

Quick independent readback of the archived tensor comparison (NumPy only):

```bash
python3 scripts/experiments/opening_bevel/readback.py docs/results/opening-bevel-fit
```
