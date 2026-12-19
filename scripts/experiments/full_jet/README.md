# Complete fitted first-jet crossing experiment

[Protocol](../../../docs/results/full-jet-crossing-protocol.md) ·
[Results](../../../docs/results/full-jet-crossing.md). Claim, not a production
solver. The controls are the previously published P4/P5 and immersed THB
fields on the **bevelled** part. No FEM data is needed to extract or solve.

Use the [opening-bevel recipe](../opening_bevel/README.md) through the
original polynomial `fitted.json` in `$A` (used only for singular metadata),
including the Rust release builds and verification of archived input hashes.
Build `retile_interfaces` as in [the retiling contract](../../../docs/capabilities/retile-sweep-interfaces.md).
`R` denotes the root of this checkout. `MKLROOT` must contain the LP64
runtime `lib/libmkl_rt.so.3`. This run used system Python 3.12 with NumPy
1.26.4, SciPy 1.11.4, SymPy, Matplotlib and optionally VTK 9.1 for export.
Use a new private directory: the files produced at each step are inputs to
the next step, not an interchangeable cache.

```bash
set -eu
export F=$R/scripts/experiments/full_jet D=$R/scripts/experiments/mixed_c1
export PYTHONPATH=$F:$D:$R/scripts/experiments/opening_bevel:$R/scripts/experiments/retiled_hybrid:$R/scripts/experiments:$R/scripts:$R/tests/references:$R/scripts/experiments/crossed_localization
export LD_LIBRARY_PATH=$MKLROOT/lib:${LD_LIBRARY_PATH:-} MKL_THREADING_LAYER=GNU
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 MPLBACKEND=Agg
py(){ /usr/bin/python3 -s "$@"; }
cd "$(mktemp -d)"
ln -s "$A/job.json" .
"$R/target/release/solidcraft-trivariate" audit-native-feature "$A/feature.json" native.step >audit.json
"$R/target/iter/examples/retile_interfaces" "$A/feature.json" 100 1024 >feature.json 2>splices.log
"$R/target/release/examples/physical-grid-cells" feature.json >cert.jsonl
py -c 'from atlas import transfer; import sys; transfer(sys.argv[1],"splices.log")' "$A/fitted.json"
py "$F/test_jets.py"
py "$R/scripts/experiments/opening_bevel/test_check.py"
py "$F/domain.py" "$A/feature.json"
py "$F/jets.py"
py "$F/solve.py" 10 14
py "$F/score.py"
py "$F/support.py"  # post-score location diagnostic only
py "$F/inspect_solution.py" .
py "$F/volume.py"  # optional, requires VTK
```

`domain.py` checks the source audit and input hashes. `jets.py` requires
exact rank, continuity and polynomial reproduction before writing the
floating extraction. `score.py` alone opens the archived comparison after
both solves. A completed script does **not** imply a passed benchmark.
For a short recheck run `py "$F/inspect_solution.py" "$R/docs/results/full-jet-crossing"`
with the above paths. This verifies profile scores from principal values
and regenerates the figure. It does not re-solve or recheck all faces.
`crossing-q14.vtu` is a visualization sampled on separate per-chart 5³
linear subcells, with unaveraged point values, displacements in mm and
stress in MPa. It is not the rational geometry, an FEM mesh or a validated
stress prediction. Use `native.step` for the CAD boundary.
