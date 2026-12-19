# Retiled fitted and hybrid study: replay

[Protocol](../../../docs/results/retiled-hybrid-protocol.md). Research use only.
This does not change the default field, geometry builder or host document.
Use a fresh private work directory and the Python, LP64 MKL, Eigen, compiler
and Rust setup of [material sites](../material_sites/README.md). Do not load
an untrusted `shape.so` or use an analysis wrapper as a CAD document.

1. Follow [opening bevel](../opening_bevel/README.md) through the native
   input check, body audit, polynomial solve and the two original rational
   solves in `$A` (the latter needed only by `old_faces.py`). No new FEM
   solve required. Use the `PYTHONPATH` additions from material sites.
2. Build `$R/target/iter/examples/retile_interfaces` as in the
   [capability](../../../docs/capabilities/retile-sweep-interfaces.md).
   The archive includes the actual 15973 sites used. To regenerate, follow
   the material-sites instructions through grid generation and `sites.py
   --fine`, using the **original** audited model, not the reconnected copy.
   No displacement data enters the site selection.

```bash
set -eu
export H=$R/scripts/experiments/retiled_hybrid
export PYTHONPATH=$H:$D:$E:$PYTHONPATH
export Z=$R/docs/results/retiled-hybrid
export Y=$(mktemp -d)
cd "$Y"
ln -s "$A/job.json" .
cp "$Z/sites.npz" .
bash "$E/build.sh"
python3 "$E/test_sites.py"
python3 "$H/test_hybrid.py"
"$R/target/iter/examples/retile_interfaces" "$A/feature.json" 100 1024 >feature.json 2>splices.log
"$R/target/release/examples/physical-grid-cells" feature.json >cert.jsonl
python3 "$H/atlas.py" "$A/fitted.json" splices.log
for q in 6 8; do
  python3 "$R/scripts/experiments/affine_space.py" . "$q" --smooth --rails --matched
done
python3 "$H/bubbles.py"
for q in 4 6; do
  python3 "$H/couple.py" "$q"
  python3 "$H/condense.py" "$q"
done
for field in fit control hybrid; do python3 "$H/compare_fields.py" "$field"; done
python3 "$H/old_faces.py" "$A"
python3 "$H/effects.py"
MPLBACKEND=Agg python3 "$H/plot.py" .
```

`condense.py ORDER --replay` reads saved coefficients and rechecks the full
residual, loads, half-work and reaction without refactorizing. The comparison
requires the original archived FEM, at the digest in `compare_fields.py`.
Without solver outputs, run `python3 "$H/read_scores.py" "$Z"` for the
independent principal-value readback (NumPy only). It checks profile, base,
trace and order verdicts from the archived metrics and tensors; it is not
another solve or an independent recomputation of the interface traces.

The `fit` contact maxima in `before.json` are at corresponding *parameter*
samples of the original and displaced separators, not identical XYZ. The
stress change decomposition in `effects.json` uses the common physical XYZ:
the change of MLS coefficients and the direct bubble contribution are
tensors. Their norms need not add. Local changes in von Mises are evaluated
as differences in the stated order, not as the von Mises of a difference.
