# Stress on two intersecting cuts with separated spline supports

[Protocol 15114410](mixed-support-fem-protocol.md) · [Measurements](mixed-support-fem/metrics.json) · [Two-bar control](mixed-separated-field.md)

**Follow-up.** The [matched depth-five comparison](mixed-matched-five.md)
now holds the THB space fixed and solves on both atlases. The earlier
experiments below retain their original grids and outcomes.

**Separation passed the improvement test on the specified local grid.
It failed the stress acceptance tests.** Giving disconnected pieces of a
basis function their own coefficient removes an artificial kinematic tie.
That operation adds no knots near a tip. The maximum can still land on the
wrong end of the opening. The physical displacement field here is immersed
C¹ Q2. The spline strips describe the integration domain.

**Plot key.** Published THB depth 5 reuses the earlier native atlas of
622 charts. Uniform and local 9 or 15 use the new mixed atlas. Both
families use immersed physical displacement fields. The [completed
replay](mixed-plane-replay.md#which-geometry-was-used) distinguishes the
geometry experiment from the stress comparison.

## Read the profiles first

At 0.5 mm inside the wall, each entry lists the first section (Y = −19.4705
mm) then the second (Y = −14 mm). Errors are discrete relative norms over
all 2,224 stations on each closed curve. The tensor norm includes both
off-diagonal entries of each symmetric pair. Motion measures the straight
distance to the largest P5 sample on that curve.

| Grid | Coefficients | Free displacement DOFs | von Mises L² (%) | Tensor L² (%) | Peak (MPa) | Motion (mm) |
|---|---|---:|---:|---:|---:|---:|
| Uniform 9 | Shared | 1,617 | 66.78 / 68.50 | 126.11 / 131.53 | 2.88 / 3.03 | 23.28 / 19.15 |
| Uniform 9 | Split | 1,683 | 70.45 / 72.33 | 113.49 / 115.28 | 3.63 / 3.63 | 8.25 / 33.88 |
| **Local 9** | **Shared** | **4,914** | **70.27 / 71.83** | **120.30 / 122.33** | **4.73 / 4.79** | **39.38 / 3.05** |
| **Local 9** | **Split** | **5,073** | **58.23 / 58.49** | **101.12 / 101.83** | **5.02 / 5.05** | **40.06 / 2.31** |
| Uniform 15 | Shared | 5,610 | 79.10 / 81.61 | 152.25 / 160.28 | 3.33 / 3.46 | 35.57 / 6.90 |
| Uniform 15 | Split | 5,772 | 61.01 / 61.80 | 105.61 / 107.17 | 4.82 / 4.81 | 39.45 / 2.93 |
| Local 15 | Shared | 16,746 | 68.18 / 68.09 | 112.05 / 113.99 | 5.48 / 5.66 | 40.54 / 1.72 |
| Local 15 | Split | refused | — | — | — | — |
| Published depth 5 | Shared | 65,970 | 0.50 / 0.59 | 1.42 / 1.11 | 6.56 / 6.44 | 0 / 0 |
| FEM P5 | Reference | 995,340 | — | — | 6.59 / 6.47 | — |

The primary comparison improves all four norms but misses the first peak
by about 40 mm. Uniform 9 actually gets worse in von Mises on both lines.
For uniform 15 the four norms decrease but the second peak moves farther
away. The refused pair has no verdict on relative accuracy. All completed
mixed runs miss both 5% profile gates at 0.5 mm and also fail the 1 mm
profile test. The published depth-five field meets the specified profile,
energy and raster targets. Its atlas, grid, integration and extension differ.
It shows the spatial resolution achieved previously. It cannot isolate
the effect of separation or establish a cost advantage.

![Full 0.5 mm profiles on both planes](mixed-support-fem/profiles.png)

## Inspect the sections

![First section, common scale](mixed-support-fem/plane-0.png)
![Second section, common scale](mixed-support-fem/plane-1.png)

The round has radius 2 mm. Below its layer, invert the monotone cubic
sweep abscissa and evaluate both transverse intervals. Use every containing
source and require a unique fragment on the selected leaf. Compare with
the parameter-based evaluator on all 365 original sweep regions. The
first driver (1d3cfa16) refused three split evaluations by asking the
lower locator to check the upper layer. Revision 9e5ceb6b checks known
source parameters there and independently inverts the 297 lower test
points. It keeps all frozen comparisons, thresholds and probes unchanged.

All 8,896 line points were in the mixed domain. Each 0.05 mm inspection
raster retains 259,135 common samples, excludes two FEM points and keeps
the FEM maximum. The reference panels show the original P5 raster. No
mixed raster meets the two peak criteria together. The first raster peak
is 5.58 MPa for local 9 split and 15.22 MPa for P5. These peaks are much
closer to the wall than the 0.5 mm profiles. Neither the raster nor the
line tests certify a wall supremum or an unrestricted volume maximum.

## What was solved

Start with the typed operations, dropping the cached body. Partial and
strip construction produced identical section streams in 1.37 and 2.07 s
respectively. The mixed domain has volume 166928.724813 mm³ and loaded
area 3066.944649 mm². P5 has 166928.957782 mm³ and 3066.957279 mm².
Both differences are within 0.1%. These are different approximations to
the same design. Global measures alone cannot prove local boundary identity.

Local means one split in all directions in the central band of the sweep.
Both variants integrate the same regrouped sections at order 23. The two
cases also differ in how they extend small supports and impose the clamp.
DOFs are free vector components. The solve includes grid preparation and
equilibrium. Sampling includes ownership, gradients and comparisons.
Timings in seconds are single observations. The two historical calculations
used different workflows and solvers. No speed ranking follows.

| Grid | Leaves | Split functions | Shared / split energy (N mm) | Shared / split solve (s) | Shared / split sampling (s) |
|---|---:|---:|---:|---:|---:|
| Uniform 9 | 270 | 45 | 1.119176 / 1.383052 | 0.44 / 1.47 | 2.62 / 2.61 |
| Local 9 | 1,320 | 159 | 1.489502 / 1.548637 | 2.20 / 3.24 | 2.43 / 2.62 |
| Uniform 15 | 1,215 | 125 | 1.262374 / 1.588721 | 2.46 / 3.37 | 2.42 / 2.65 |
| Local 15 | 5,184 | — | 1.542534 / — | 25.30 / — | 2.41 / — |
| Published THB depth 5 | 26,793 | — | 1.882851 | 288.39 | 2.62 |
| FEM P5 | 179,655 tets | — | 1.894341 | 105.78 | archived maps |

All completed solves pass the residual and balance checks. No mixed solve
comes within 1% in energy. The local 15 split stops before assembly with
`inconsistent occupied leaves`. The exact graph leaves 21 cells empty
where numerical integration deposits tiny positive volumes. A constant
rail at grid ordinate 15 drifted by up to 5.33e−15 grid units during
Bernstein evaluation. Both original and regrouped partitions show the
mismatch. Filtering small volumes would also risk dropping thin material.

## Independent reference and replay

The [archived FEM](crossed-localization.md) uses quadratic tetrahedra
with local cubic enrichment. Its levels P3, P4, P5 have 398,880, 589,788
and 995,340 free components and took 30.14, 51.68 and 105.78 seconds.
Energy changes are 0.0582% and 0.0256%. On the two half-millimetre
lines both steps pass all tests. The largest relative profile change
is 0.746% and the largest motion 0.252 mm. At 1 mm on the first plane
the last peak moves 2.893 mm, failing the location test. The P5 displacement
vector was reloaded, without solving, to recover the full tensor. Maximum
inverse error was 4.09e−14 mm or less and relative von Mises disagreement
with the saved profiles was below 8.4e−17.

Use the [original FEM environment and archived files](../../scripts/experiments/crossed_localization/README.md)
including the L5 mesh and P5.npy, with the digests checked by the reader.
A rebuilt mesh or new FE solution would need its own provenance. Use
Python 3.12 with NumPy, SciPy, SymPy and Matplotlib for the mixed run.

```bash
set -e
export FEM="$HOME/solidcraft-artifacts/peak-check"
export OUT="$HOME/solidcraft-artifacts/mixed-sweep/compare-fem"
mkdir -p "$OUT"
export PYTHONPATH="$PWD/scripts:$PWD/scripts/experiments"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
S="$PWD/scripts/experiments/crossed_localization"
R="$PWD/tests/references"
cargo build --locked --release --example mixed_moments
(cd "$FEM" && PYTHONPATH="$S:$PYTHONPATH" LD_LIBRARY_PATH="$FEM/.venv/lib:${LD_LIBRARY_PATH:-}" MKL_THREADING_LAYER=GNU \
  .venv/bin/python3 "$R/mixed_fem_tensor.py" "$OUT/tensor.npz")
python3 "$R/compare_mixed_fem.py" "$FEM" "$OUT" --kernel "${CARGO_TARGET_DIR:-target}/release/examples/mixed_moments"
python3 "$R/plot_mixed_fem.py" "$FEM" "$OUT"
```
