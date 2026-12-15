# Stress localization after transverse THB refinement

**Both profiles at 0.5 mm pass.** At each section the refined physical C¹
field selects the same peak station as the independently assembled whole-body
FEM (995,340 free displacement DOFs). THB has 65,970 free DOFs.
The original C¹ grid (14,316 free DOFs) missed the first peak by 2.81 mm and selected
the opposite tip on the other section. This is a result on one known
part. Neither a global peak nor a general error bound follows.

[Before refinement and FEM convergence](crossed-localization.md) ·
[Frozen protocol](physical-thb-protocol.md) ·
[All measurements](physical-thb/comparison.json) ·
[Compressed field](physical-thb/result.json.gz)

See also [equilibrium-driven marking](adaptive-grid.md) on the same inputs.

## Elapsed time on the whole solid

These are the original observations. The [accelerated replay](../reviews/thb-moments.md)
reports the later calculation and command times for the same two THB fields.

| Field | Free displacement DOFs | Calculation (s) | Full command (s) |
|---|---:|---:|---:|
| Physical C¹ grid | 14,316 | 31.98 | Unrecorded |
| Transverse THB | 65,970 | 288.39 | 303.13 |
| FEM P2 with local P3 (P5) | 995,340 | 105.78 | 107.13 |

The calculation includes assembly, solution and equilibrium checks.
IGA starts with certified charts. FEM starts by reading an existing mesh.

The full command includes the calculation, startup and output. It includes
chart certification for THB and volume sampling for FEM. Mesh generation
and the separate section plots are outside both timers. These single runs
used different work budgets and cannot establish a speed ranking.
See the [nine FEM timings](crossed-localization.md#fem-convergence-and-failures)
for the mesh and enrichment sequence.

## Compare at a controlled distance from the wall

![Four aligned profiles near the left and right bends](physical-thb/traces.png)

The zero on each graph is the nearest station to maximum sketch curvature
at that tip. The dashed orange FEM curve nearly covers the green THB curve.
The original grey curve has the correct continuity but insufficient spatial
resolution. A stress maximum need not occur at an extremum of curvature.

Each line below uses all 2,224 original material stations on a closed profile.
Evaluate the displacement derivative and the isotropic stress at the same
physical points. The relative discrete L² difference is the Euclidean norm
of the von Mises differences divided by the norm of the FEM values.
Peak amplitude discrepancies also use FEM as denominator. Distance is
the straight-line separation of the two winning samples.

| Y (mm) | Offset (mm) | THB, 65,970 free (MPa) | FEM, 995,340 free (MPa) | Peak difference | Profile L² | Separation (mm) |
|---:|---:|---:|---:|---:|---:|---:|
| −19.4705 | 0.5 | 6.5622 | 6.5930 | 0.467% | 0.500% | 0 |
| −14 | 0.5 | 6.4436 | 6.4718 | 0.436% | 0.586% | 0 |
| −19.4705 | 1 | 4.9934 | 4.9687 | 0.499% | 0.501% | 2.893 |
| −14 | 1 | 4.7687 | 4.8006 | 0.665% | 0.669% | 0.107 |

At 0.5 mm the right tip wins on the first profile at (X,Z) =
(32.0275,31.6378) mm. The left tip wins on the second at
(−9.7106,33.2700) mm. The original L² differences were 47.94% and
48.78%. Zero separation means **the same station**, within the sampling
resolution. On the first 1 mm trace two nearby-in-value maxima exchange
rank. The FEM sequence itself failed its location test there. The protocol
excluded location at 1 mm before the THB solves.

## Compare the two inspection windows

![Fixed grid, adaptive grid, FEM, and signed stress differences on both sections](physical-thb/maps.png)

The maps use a common 0–16 MPa scale for all three fields and a separate
±0.25 MPa scale for THB minus FEM. Each pixel is an evaluation on the
original 0.05 mm raster with the same material mask. No averaging or
interpolation from a display mesh enters the comparison.

| Y (mm) | Left THB / FEM (MPa) | Right THB / FEM (MPa) | Peak distance (mm) | Raster L² |
|---:|---:|---:|---:|---:|
| −19.4705 | 12.901 / 12.977 | 15.137 / 15.220 | 0 | 0.967% |
| −14 | 13.128 / 13.189 | 14.778 / 14.768 | 0.255 | 1.110% |

The raster includes points within a few micrometres of the boundary.
On the primary cut both fields peak at (31.80,31.00) mm, about 0.23 mm
from the tightest sketch bend. The 213,346-point VTU instead samples
15.626 MPa at (31.824,−19.4705,30.882) mm. These are different sample
sets. **Do not use the VTU maximum as a converged surface value.**
The sharp slot termination at Y = 15 mm and the extremely short changes
of wall tangent described in the first report remain unresolved.

## What changed in the approximation

Keep the same 622 certified charts, geometry, material (70,000 MPa, ν =
0.33), complete base clamp and −1 MPa axial traction. Use the same
13 × 21 × 13 background grid in its local frame. The
[transverse THB construction](../capabilities/physical-grid.md#optional-transverse-thb-refinement)
marks concave swept free walls from their geometry alone. The field stays
quadratic and C¹. Five local halvings bring the smallest transverse pitch
to about 0.12 mm. The original sweep pitch remains 3.69 mm.
There are 26,793 background leaves including voids. The support extension
and integration panels also differ from the original uniform run.
This comparison evaluates the combined method. It does not isolate a
benefit due solely to truncation.

| Depth | Volume order | Free components | Energy gap to FEM | L² at 0.5 mm, first / second | Raster peaks, first / second (MPa) | Individual gates |
|---:|---:|---:|---:|---:|---:|---|
| 2 | 6 | 42,849 | 0.695% | 3.172% / 3.381% | 12.339 / 12.012 | Fail |
| 3 | 6 | 50,178 | 0.616% | 0.824% / 0.913% | 14.622 / 14.270 | Pass |
| 4 | 6 | 58,110 | 0.610% | 0.559% / 0.625% | 15.212 / 14.870 | Pass |
| 5 | 6 | 65,967 | 0.610% | 0.545% / 0.615% | 15.137 / 14.778 | Pass |
| 5 | 8 | 65,973 | 0.607% | 0.507% / 0.602% | 15.138 / 14.779 | Pass |
| 5 | 10 | 65,973 | 0.606% | 0.504% / 0.588% | 15.144 / 14.785 | Pass |
| 5 | 16 | 65,970 | 0.607% | 0.500% / 0.586% | 15.137 / 14.778 | Pass |

At depth two both raster amplitudes miss by more than 18%. The second
raster puts the higher stress on the wrong side. Two offset amplitudes
also exceed 5%. An energy gap below 1% did not detect these failures.

The final energy is 1.882850709 N mm against 1.894340863 N mm on the
995,340-component P5 FEM (quadratic tetrahedra with local cubic
enrichment). The projected residual is 5.61 × 10⁻¹⁴ and the relative
force imbalance is 2.42 × 10⁻¹². Volume is 166928.990218 mm³ and loaded
area is 3066.947842 mm². The driver evaluated 309,366,784 volume samples.

### Keep the extension fixed for the quadrature check

All runs use face order 16. Small changes in the integrated support
measure can switch weak coefficients. Even two runs of equal dimension
can use different stencils. Reassemble at volume order 10 using the
**identical extension matrix selected at order 16**, including the clamp.
The energy changes by 0.000056% and the four profile differences range
from 0.095% to 0.106%. Both fixed-space gates pass. This bounds observed
sensitivity at those orders only.

## Reproduction

The protocol was committed at `4c9e9bfb`. Implementation `e6a43559`
includes the hierarchy and solver. The CLI result was obtained during
development. The final assembly replay using stored integration moments
matches its coefficients within 3 × 10⁻¹⁶ mm. The first generated tests
caught a missing clamp pair on refined boundaries. The corrected
construction marks both clamp layers together and pairs sites at every
level. The crossed part has no change to its masks from this correction.

Use the [original FEM replay](../../scripts/experiments/crossed_localization/README.md)
to populate `FEM` with the P5 data and probes. The published run reused
these [previous FEM arrays](physical-thb/fem.sha256) unchanged. For the
THB calculation use NumPy 2.4.4 and SciPy 1.17.1 on Python 3.12.3.
The reported solves used the separately installed LP64 MKL library for
factorization only. Omitting its environment settings selects SuperLU.
A separate SuperLU replay at depth three gave 1.88266640508627 N mm.

```bash
set -e
export FEM="$HOME/solidcraft-artifacts/crossed-replay"
export A="$HOME/solidcraft-artifacts/thb-replay"
S="$PWD/scripts/experiments/crossed_localization"
R="$PWD/docs/results"
mkdir -p "$A"
unzip "$R/crossed-localization/inputs.zip" -d "$A"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
export LD_LIBRARY_PATH="$FEM/.venv/lib:${LD_LIBRARY_PATH:-}"
export SCT_THB_DIRECT=mkl MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=3
cargo build --release --locked --offline --example physical-grid-cells
python3 scripts/solve_native.py --model "$A/feature.json" --job "$A/job.json" \
  --engine rust --thb-levels 5 --output "$A/solve"
cp "$A/solve/result.json" "$A/"
python3 "$S/thb_study.py" "$A" "$FEM" "$A/report"
python3 "$S/thb_figures.py" "$FEM" "$A/report/h5q16.npz" "$A/report"
```

To inspect the saved field without a solve, extract the input archive as
above and run the following from the repository root with the same paths.

```bash
(cd "$R/physical-thb" && sha256sum -c run.sha256)
gzip -dc "$R/physical-thb/result.json.gz" > "$A/result.json"
python3 "$S/thb.py" "$A/result.json" "$A/job.json" "$FEM" "$A/check"
python3 "$S/thb_figures.py" "$FEM" "$A/check.npz" "$A"
```
