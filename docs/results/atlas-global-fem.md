# Automatic physical THB on the rounded end-fan atlas

[Protocol](atlas-global-fem-protocol.md) `70c7fb62` · [adapter](../capabilities/atlas-global-thb.md)
`a868204d` · comparator `d367f71f` · [measurements](atlas-global-fem/metrics.json) ·
[load and material](atlas-global-fem/job.json).

**The new solve on the actual 566-element fan passes the prescribed energy,
profile, localization and jump checks.** This is one known rounded history,
not a validation of arbitrary geometry. It does not repair the [failed fitted
space](wall-field-fem.md). It substitutes a different displacement space on
exactly the same integration atlas; more unknowns, no equal-cost comparison.
The original 54 logical and 96 working C⁰ contacts remain in the geometry.

![Stresses at the ends of the opening](atlas-global-fem/profiles.png)

The plot zooms into the half-millimetre inward profiles. Markers locate the
maximum of the *whole sampled line*, not a maximum on the surface. The two
winning ends switch between sections. No smoothing or projection from FEM.

## What the solve used

One connected audited rational atlas with boxes and terminal triangular
prisms, planar start clamp, −1 MPa on the horizontal end (not the round),
70,000 MPa and ν=0.33. Integrate over those charts, using Duffy coordinates
for prisms. A global C¹ physical quadratic THB space replaces the fitted
lift and local patches. No need to invert a singular geometry derivative to
compute its basis gradients. The solve reads **no** case history, prior
masks, reference fields, probes or tip locations. Marking is by signed
curvature on exposed projected rails, not estimated stress. The whole depth
shares the transverse subdivision. The pilot selected 21×13×13 base cells,
five transverse refinement levels, 21,996 leaves and 63,135 displacement
components before the material support screen (budget 65,000).

## Frozen comparison

Independent enriched tetrahedral P5 archive, 995,340 free components, checked
against the archived probes and tensor. No FEM rerun. Geometry fit differences
remain: q8 volume 166928.422 vs 166928.958 mm³, loaded area 3066.939 vs
3066.957 mm². All 8,896 stations invert into the actual fan. Section A is at
Y=−19.4705 mm, B at −14 mm; the analysis code was frozen before scoring B,
not a previously unseen design. Position means distance between sampled
winners. The location on A at 1 mm is **unresolved** because the FEM reference
is not stable there; agreement of a sampled station cannot settle it.

| q8 line | von Mises relative L² | Tensor relative L² | FEM → THB peak MPa | Peak error | Movement mm |
|---|---:|---:|---:|---:|---:|
| A 0.5 mm | 0.600% | 1.604% | 6.593 → 6.566 | 0.403% | 0, right |
| B 0.5 mm | 0.703% | 1.391% | 6.472 → 6.457 | 0.235% | 0.052, left |
| A 1 mm | 0.603% | 1.569% | 4.969 → 4.993 | 0.497% | unresolved |
| B 1 mm | 0.761% | 1.366% | 4.801 → 4.769 | 0.663% | 0.107 |

P5 energy 1.894341 N mm; q8 1.881652 (−0.670%), q6 1.881616. Relative
residual and imbalance below 1e−12. Both orders pass the four profile gates
and the two primary location gates. Masks match, but the 0.001 support
screen leaves 54,114 free components at q8 vs 54,105 at q6. This is a
sensitivity check including support selection, **not** a fixed-space
quadrature proof. Energy changes by 0.00192%, profile norms by at most
0.221%. q6 peak movement on A at 0.5 mm is 0.156 mm; do not infer exact
location from the q8 match. No refinement convergence claim.

## Jumps on the same-solution field (q8)

| Contacts | Count | Max Frobenius jump MPa | Max normal traction jump MPa |
|---|---:|---:|---:|
| Native working atlas | 1,145 | 1.73e−13 | 1.28e−13 |
| Meeting a cut wall | 686 | 1.73e−13 | 1.28e−13 |
| Meeting a midpoint-classified reentrant edge | 175 | 1.73e−13 | 1.28e−13 |
| Working C⁰ subset | 96 | 1.21e−13 | 8.61e−14 |
| THB leaf fragments | 66,012 | 9.11e−11 | 6.30e−11 |

At each native contact use 4×4 interior Gauss points on each chart and
compare coordinates (maximum mismatch 2.14e−14 mm) and the global field
there. This checks compatibility of the maps, **not** two independent
piecewise solutions. The actual field jumps are checked separately using
both adjacent leaf polynomials at 4×4 points on every common fragment,
including 8,632 level transitions and background outside material. Both
orders below 1e−5 MPa. Sampling is not a bound at a singular rail. Nothing
here excludes an artificial coupling across a thin void or qualifies a
crack, contact, different load, or a full-wall peak. Test independent
near-touching-wall histories before routing any production solve here.

## Replay from the repository

Read the [illustrated procedure and comparison with earlier immersion](../rtd/reference/atlas-protocol.rst)
first. The [archive](atlas-global-fem/replay.zip) contains the audited fan,
the contact ledger and lift used by the comparator, both saved global
solutions, the previous fitted curves and the archived FEM samples and
tensors. The [file list](atlas-global-fem/replay.sha256) identifies every
input. This replays the measurements, not the independent FEM solve.

### Check the saved fields (no Rust build or MKL required)

Run from the repository root with Python 3.12, NumPy, SciPy and unzip.
Use a temporary home for the reader, **not** for the rest of the shell.
The diagnostic knows the fixed sections; the solver below does not.

```sh
export PYTHONPATH=$PWD/scripts:$PWD/scripts/experiments:$PWD/tests/references
export OPENBLAS_NUM_THREADS=1
T=$(mktemp -d)
S=docs/results/atlas-global-fem
unzip -q "$S/replay.zip" -d "$T"
(cd "$T" && sha256sum -c -) < "$S/replay.sha256"
R="$T/solidcraft-artifacts/mixed-sweep/atlas-global/direct"
HOME="$T" python3 scripts/experiments/wall_fem/atlas_check.py "$R"
python3 - "$S/metrics.json" "$R/metrics.json" <<'PY'
import json, sys
from pathlib import Path
original, replay = (json.loads(Path(p).read_text()) for p in sys.argv[1:])
for before, after in zip(original['orders'], replay['orders'], strict=True):
    assert before['sha256'] == after['sha256']
    assert after['base_pass'] and after['stress_pass'] and after['jump_pass']
    print('verified order', after['order'], 'free components', after['free_dofs'])
assert replay['same_masks'] and replay['stability_pass']
PY
```

Compare the numerical gates, not just the file bytes: roundoff may vary
across BLAS builds. To redraw the figure (Matplotlib, overwrites the tracked
PNG), use `HOME="$T" python3 scripts/experiments/wall_fem/plot.py --atlas "$R/profiles.npz"`.

### Solve again on the same material

Keep `T` from above. Only `fan.data` and the job are case inputs to the
solver. The optional [sketch-to-bridge replay](independent-sweep-rails.md#replay-and-readback)
and [7/64 transition](turning-sweep.md#reproduction) rebuild that atlas
from the tracked history with a full Git checkout. Use a fresh output
directory and a cached Cargo environment. Set `MKLROOT` to the actual
runtime location if different. The initial SciPy factorization was
interrupted; both reported solves used the same MKL configuration.

```sh
export PYTHONPATH=$PWD/scripts:$PWD/scripts/experiments:$PWD/tests/references
export MKLROOT=${MKLROOT:-$HOME/solidcraft-artifacts/peak-check/.venv} MKL_THREADING_LAYER=GNU
export LD_LIBRARY_PATH=$MKLROOT/lib:${LD_LIBRARY_PATH:-}
export MKL_NUM_THREADS=3 OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1
export SCT_THB_THREADS=3 SCT_THB_DIRECT=mkl RAYON_NUM_THREADS=4 SCT_THB_STENCIL=rust
cargo build --release --locked --offline --example physical-grid-cells
B=target/release/examples/physical-grid-cells
D=$(mktemp -d)
A=$T/solidcraft-artifacts/mixed-sweep/turning/wide/fan.data
J=docs/results/atlas-global-fem/job.json
for q in 6 8; do
  /usr/bin/python3 -m atlas_thb.solve "$A" "$J" "$D/q$q.json" --kernel "$B" --q "$q"
done
HOME="$T" /usr/bin/python3 scripts/experiments/wall_fem/atlas_check.py "$D"
HOME="$T" /usr/bin/python3 scripts/experiments/wall_fem/plot.py --atlas "$D/profiles.npz"
/usr/bin/python3 tests/atlas_thb_covariance.py "$A" "$J" "$D/q8.json" "$B"
```

No production, host or geometry asset changes. Generated adapter tests
check invariance and analytic quantities, not FEM accuracy across designs.
