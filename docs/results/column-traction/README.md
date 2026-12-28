# Claim · Measured traction jumps on one counterbored plate

[Protocol](protocol.md) committed in d0565b2db before traction evaluation.
Single public case. The deployed column-elasticity executable matches
the release build of 195b1ad0d. Use the original saved counterbored_plate
design from the [installed run](../../capabilities/column-study.md).
Clamp feature-1, load only the first seat (feature-3, 54.78152 N).
The nominal stress is the applied compressive force divided by the
annular area, 1 MPa. The pressure is independent of the mesh.

## Reproduction

In this directory with NumPy and SciPy, using the original checked native
body and an empty output directory, run

```sh
python3 collect.py "$SOLVER" "$BODY" "$OUTPUT"
python3 audit.py "$BODY" "$OUTPUT"
```

The collection uses the existing --at command in batches to respect
command-line size limits. Every batch repeats the same physical solve.
The metadata including work must agree across all batches. Do not use
optimized Python with assertions disabled. The audit can run alone on
the archived h4.npz, h3.npz and h2.npz.

For each of 52 partial and 40 complete interface records, compare
the two one-sided stress tensors at 210 paired stations including
66 original witnesses. Evaluate the projected vector difference
using a common normal and independently check the sum with each
side's own outward normal. The surface Jacobian comes from SciPy
B-spline derivatives on the native rational edge, independent of
the Rust field implementation. The visualization grid is never read.
Checks include equal physical locations, opposite normals, matching
surface measures, tensor symmetry, displacement continuity and
synthetic fields with known traction jumps.

In [summary.csv](summary.csv), grid all combines both sets for the
maximum. RMS uses only the 144 Gauss points per record weighted by
physical wall area, with the distance mask applied at those points.
The zones approximate surface integrals, not exact clipped areas.
Inner is a subset of near. The edge has zero area. Its witnesses still
count in maxima. Multiple interface incidences can share a physical
point. At knots, use the probe evaluator's first containing chart and
occupied slab. Values at sharp re-entrant edges are discrete traces
and should not be read as finite physical limits.

## Results

All values below are percentages of 1 MPa, with 19320 paired samples
per level. The largest two-sided displacement mismatch was below
5.2e-21 mm and the independent position mismatch below 4.5e-14 mm.
The three spacing targets do not imply nested grids.

| Metric | 4 mm | 3 mm | 2 mm |
|---|---:|---:|---:|
| Scalar coefficients before fixing the base | 50160 | 70458 | 157830 |
| Beyond 1 mm, sampled maximum | 9.864 | 8.687 | 6.191 |
| Beyond 1 mm, surface RMS | 0.374 | 0.303 | 0.218 |
| Through 1 mm excluding the edge, maximum | 79.324 | 73.658 | 81.025 |
| Through 1 mm excluding the edge, surface RMS | 15.698 | 14.876 | 14.457 |
| Through 0.1 mm excluding the edge, surface RMS | 33.368 | 31.674 | 35.560 |
| On the edge, maximum | 90.046 | 83.722 | 98.715 |
| All walls, surface RMS | 2.881 | 2.724 | 2.640 |

The sampled peak at all levels is on partial wall 67 at (15, 10, 5)
mm on the loaded shoulder. The largest off-edge value in the band
is 0.08441 mm from that shoulder. The nearest nonzero sampled distance
is 0.08441 mm. No estimate between these points is implied. At 2 mm,
the one-millimetre band accounts for approximately 3.31% of sampled
wall area and 99.34% of the integrated squared jump. This fraction
is area times squared zonal RMS divided by the same quantity overall.

Away from that band the partial-wall maxima are 9.864%, 5.974% and
3.937%. The largest away value on the finest grid is on complete wall
26 at (10, 5, 10) mm. The geometry and loading locations differ between
the two groups. Their raw maxima cannot isolate the effect of partial
matching. The displacement trace alone does not bound the traction
jump. This is an interfacial equilibrium diagnostic, not a local stress
error estimate or a replacement for the independent FEM comparison.
