# Two integration domains on one depth-five THB space

[Frozen protocol 001822a6](mixed-matched-five-protocol.md) ·
[Measurements](mixed-matched-five/metrics.json) ·
[Mixed q16 field](mixed-matched-five/mixed16.json.gz) ·
[Earlier tests on coarser mixed grids](mixed-plane-replay.md)

**The transfer passed on the rounded two-cut part.** The new mixed
geometry supports a fresh immersed solve at the resolution previously
tested only on the earlier atlas. On both sections all three fields
pick the same maximum station 0.5 mm inside the wall. The winning tip
switches from right to left. The largest relative change of a von Mises
profile between the two atlases is 0.0264%.

| Integration domain | Displacement space | Free components | Energy (N·mm) | Calculation (s) |
|---|---|---:|---:|---:|
| Independent reference, 179,655 tetrahedra | P2 FEM with local P3 enrichment | 995,340 | 1.89434086 | 105.78 |
| Earlier native atlas, 622 charts | Immersed Q2 C¹, five THB refinements | 65,970 | 1.88285071 | 49.01 |
| Direct mixed atlas, 449 pieces | Same immersed Q2 C¹ space | 65,970 | 1.88285149 | 52.45 |

The two THB calculations share their basis. **Each solves for its own
coefficients.** The mixed construction starts from the operations in the
[original history](crossed-localization/inputs.zip) after dropping the
cached body. It recovers 363 polynomial pieces from 27 local B-spline
strips and retains two triangular prisms and 84 rational bands. Its
24 partial joins stay in place. The strips reproduce the direct partial
plan byte for byte. The earlier atlas and mixed atlas have slightly
different boundary fits to the same design.

The local strips describe material. THB describes the mechanical field.
This calculation does not establish a global U-spline or T-spline
displacement basis, or a method for independently generating an equally
effective hierarchy from a new mixed part.

![FEM, earlier atlas and mixed atlas on the same sections](../rtd/_static/atlas/matched-five.png)

## Stress at fixed distances from the wall

A and B denote planes Y = −19.4705 and −14 mm respectively. The norms
are relative to the archived whole-solid [FEM P5](crossed-localization.md).
Each line uses 2,224 fixed physical stations. The tensor norm counts
both entries in each symmetric pair. The last column compares the two
immersed von Mises profiles directly, relative to the earlier q16 field.

| Plane and offset | FEM peak (MPa) | Earlier / mixed peaks (MPa) | Earlier / mixed von Mises L² (%) | Earlier / mixed tensor L² (%) | Peak motion vs FEM, both (mm) | Between atlases L² (%) |
|---|---:|---:|---:|---:|---:|---:|
| A · 0.5 mm | 6.5930 | 6.5622 / 6.5642 | 0.500 / 0.496 | 1.416 / 1.412 | 0 | 0.0253 |
| B · 0.5 mm | 6.4718 | 6.4436 / 6.4398 | 0.586 / 0.585 | 1.110 / 1.111 | 0 | 0.0264 |
| A · 1 mm | 4.9687 | 4.9934 / 4.9936 | 0.501 / 0.500 | 1.416 / 1.412 | 2.893 | 0.0158 |
| B · 1 mm | 4.8006 | 4.7687 / 4.7681 | 0.669 / 0.671 | 1.173 / 1.174 | 0.107 | 0.0163 |

At 1 mm on A, the FEM peak still changes lobes between P4 and P5.
Its position remains unresolved. The protocol tests amplitudes and
profile norms there. At 0.5 mm the [FEM checks](mixed-support-fem.md#independent-reference-and-replay)
pass on both planes. The two THB results were evaluated after the
[comparison code](../../tests/references/compare_matched_five.py) was
committed at b4f47fc3, including the check on B. Both planes were known
from previous studies.

![Profiles of von Mises stress and signed differences](../rtd/_static/atlas/matched-profiles.png)

## Why the crosses on the maps can point to the other tip

The 0.05 mm inspection grid includes samples much closer to the wall.
Its maximum is on the right in both planes. Each grid retains the FEM
maximum and 259,135 common samples after excluding two FEM points outside
the mixed plan. A supplementary [inverse check](mixed-matched-five/coverage.json)
after scoring found every retained point and all 8,896 profile stations
in the earlier chart sections at floating precision. No coordinates,
masks or gates changed.

| Grid | FEM (MPa) | Earlier (MPa) | Mixed (MPa) | Peak motion vs FEM, both (mm) | Largest absolute atlas change (MPa) |
|---|---:|---:|---:|---:|---:|
| A | 15.2199 | 15.1365 | 15.1561 | 0 | 0.03044 |
| B | 14.7679 | 14.7775 | 14.7961 | 0.255 | 0.02920 |

![Right tip in both sections with errors on separate scales](../rtd/_static/atlas/matched-tip.png)

The two central columns share a scale of ±0.25 MPa. The last column
magnifies the difference between the two immersed calculations to
±0.032 MPa. The samples give neither a limiting surface stress nor a
maximum over the whole solid.

## Controls and numerical checks

* The [archived grid](physical-thb.md) fixes the floating frame, initial
  spacing, five transverse masks and 26,793 leaves. We rebuilt the
  small-support extension and full base clamp once from the earlier q16
  moments. Grid, extraction and reduction digests agree in all four runs.
  The earlier q16 solve reproduces archived coefficients to 1.15 × 10⁻¹²
  relative and energy to 2.18 × 10⁻¹⁴. Shared coefficients are used
  throughout. The component-splitting experiment on a central band
  remains a separate comparison.
* For integration, the [mixed adapter](../../tests/references/matched_charts.py)
  recovers each sweep rectangle by linear interpolation across its
  cubic boundaries. This includes the vanishing width at a prism end.
  The collar uses the rational half-angle variable t with sine
  2t/(1+t²) and 1 − cosine equal to 2t²/(1+t²). Homogeneous interpolation
  at the tensor nodes supplies the existing integration helper with
  degrees (3,1,1) and (1,1,2). Away from the nodes, 27 checks per piece
  against de Casteljau and angular evaluation found coordinate differences
  below 3 × 10⁻¹⁴ mm. These checks complement the [geometric construction](mixed-local-strips.md).
  They do not prove orientation.
* Each calculation integrates −1 MPa along Z on its own flat end.
  The mixed plan has 152 loaded regions. The independent footprint
  integral uses three Gauss points on each polynomial sweep and adds
  the final collar rectangles. At both orders the mixed volume and
  area agree with the plan within 2 × 10⁻¹³ relative. Material parameters
  are E = 70,000 MPa and ν = 0.33.
* Earlier / mixed q16 volumes are 166928.990218 / 166928.724813 mm³.
  Loaded areas are 3066.947842 / 3066.944649 mm². FEM gives
  166928.957782 mm³ and 3066.957279 mm². Both THB energies lie about
  0.607% below P5. They differ by 0.0000414% relative to the earlier one.
  All four THB relative residuals are below 9 × 10⁻¹⁴ and force
  imbalances below 3 × 10⁻¹².
* Moving from q10 to q16 changes the four profiles by at most 0.106%
  on the earlier atlas and 0.100% on the mixed atlas. Energy changes
  by 0.000056% and 0.000513% respectively. Surface order stays at 16.
  Reapplying the 0.001 support threshold at q16 changes no free site.
  At q10 it would add one scalar site on each atlas, yielding 65,973
  free components. The fixed reduction keeps those changes out of the
  comparison. The measured integration sensitivity exceeds the measured
  difference between the two q16 fields. This experiment cannot rank
  the geometric fits by accuracy.

## Time and replay

| Domain | Order | Volume samples | Grid and integration (s) | Space audit (s) | Assembly and solve (s) | Profile and map evaluation (s) |
|---|---:|---:|---:|---:|---:|---:|
| Earlier | 16 | 309,366,784 | 18.97 | 0.32 | 29.72 | 3.46 |
| Mixed | 16 | 333,938,688 | 19.69 | 0.33 | 32.44 | 3.52 |
| Earlier | 10 | 75,529,000 | 7.88 | 0.26 | 29.68 | 3.42 |
| Mixed | 10 | 81,528,000 | 7.52 | 0.30 | 34.53 | 3.17 |

THB calculation time includes the first three timed columns. It excludes
geometry preparation, field output and evaluation. The mixed q16 run
also spent 1.78 s constructing the partial control stream and 2.69 s
constructing its strip counterpart. The earlier geometry and the
refinement masks were available from the archive. The FEM time comes
from its own run. These single observations cannot establish a speedup.
The mixed atlas uses fewer pieces and more volume samples in this test.

Use the [original FEM archive and environment](../../scripts/experiments/crossed_localization/README.md)
including the L5 mesh and P5.npy. The archive reader verifies the
original file digests. The measured replay reused the previously checked
tensor file. The command below regenerates it from P5 without a solve.
It contains timing metadata so its byte digest can differ. The solves
used Python 3.12, NumPy 2.4.4, SciPy 1.17.1 and MKL. The figures require
Matplotlib. Keep the output directory separate from previous studies.

```bash
set -e
export FEM="$HOME/solidcraft-artifacts/peak-check"
export OUT="$HOME/solidcraft-artifacts/mixed-sweep/matched-five-replay"
export CARGO_TARGET_DIR="$HOME/.cache/solidcraft-trivariate/mixed-sweep"
export CARGO_PROFILE_RELEASE_CODEGEN_UNITS=256 CARGO_PROFILE_RELEASE_INCREMENTAL=true
mkdir -p "$OUT"
R="$PWD/tests/references"
S="$PWD/scripts/experiments/crossed_localization"
export PYTHONPATH="$R:$PWD/scripts:$PWD/scripts/experiments"
export MKLROOT="$FEM/.venv" MKL_THREADING_LAYER=GNU
export LD_LIBRARY_PATH="$MKLROOT/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
export SCT_THB_THREADS=3 SCT_THB_DIRECT=mkl SCT_THB_STENCIL=rust
export RAYON_NUM_THREADS=4 SCT_THB_MOMENTS=rust SCT_THB_INTEGRATION=gauss
cargo build --locked --offline --release --example physical-grid-cells --example mixed_moments
B="$CARGO_TARGET_DIR/release/examples"
(cd "$FEM" && PYTHONPATH="$S:$PYTHONPATH" .venv/bin/python3 "$R/mixed_fem_tensor.py" "$OUT/tensor.npz")
for domain in earlier mixed; do
    for q in 16 10; do
        python3 "$R/matched_five.py" "$OUT" "$B" "$domain" "$q"
    done
done
python3 "$R/compare_matched_five.py" "$FEM" "$OUT"
python3 "$R/check_matched_stations.py" "$FEM" "$OUT"
python3 "$R/plot_matched_five.py" "$FEM" "$OUT"
```
