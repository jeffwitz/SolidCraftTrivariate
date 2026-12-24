# Local analysis refinement on SolidCraft extrusions

**24 December 2026 · Offline experiment.** Keep the native geometry and
the strong quadratic trace equations. Try one inexpensive strip pass,
then [complete the remaining crossings locally](closure.md). This is
the preferred experimental route for regular straight extrusions.
The original [M5 outcome](../independent-cycle/README.md) remains
inconclusive at the openings under its original protocol. No change
to the Rust solver, geometry, host route or defaults.

[Protocol](protocol.md) · [marking correction](marking.md) ·
[corner experiment](corners.md) · [M6 repeat](repeat.md) ·
[reproduction](replay.md)

## What changes in the solve

Claude proposed restricting a span to parameter rectangles and stopping
a cut in a strip against its neighbour. Each rectangle keeps the exact
bilinear geometry on the quantized input. The approximation space
changes. A smaller edge takes the polynomial trace of the larger one
by rational elimination. The extrusion uses a common thickness grid.
No multipliers, penalty, Mortar or Nitsche terms enter the equations.

We regenerated six supplied IGA runs with matching free counts and less
than 4e-10 percent difference in work and aggregate fields
([replay](replay.csv)). The comparison below uses cubic FEM on the
actual SolidCraft STEP. We reused the prior host exports and solves
for M, M4 and M5 and made a fresh export and both FEM solves for M6.
The supplied reconstructed OCCT solid and its FEM were excluded.

With six initial planar subdivisions and three through the thickness,
mark near endpoints of opening walls at most half the thickness long.
Within the local wall length use the larger of the marking parameter
and half the distance as the target for mean opposing edge length.
The [corrected inside test](marking.md) removes spurious refinement
on a side extension. At 1 mm on M5 this changes 187,551 free unknowns
to 180,621 and the opening tensor gap from 4.636% to 4.653%.
The cost table uses full free counts before bending symmetry.

## Mechanical comparison

Each error is a percentage. Stress uses the norm of the concatenated
tensor differences divided by the corresponding FEM norm at fixed
sites. The cycle samples both sides of four interfaces. Opening
samples lie 2.13 mm into material, away from sharp-edge singularities.
The six M5 probes form a diagnostic subset of the openings.

| Part and grid | Planar cells | Free unknowns | Work | Cycle stress | Opening stress | Six |
|---|---:|---:|---:|---:|---:|---:|
| M5 transfer | 1,062 | 91,539 | 0.544 | 2.643 | 14.253 | 39.429 |
| M5 short-wall tensor | 7,429 | 628,593 | 0.278 | 1.635 | 6.729 | 9.668 |
| M5 local 2 mm | 1,650 | 137,991 | 0.342 | 2.353 | 5.133 | 8.674 |
| M5 local 1 mm | 2,176 | 180,621 | 0.307 | 2.353 | 4.653 | 6.267 |
| M5 local 0.5 mm | 2,788 | 230,097 | 0.292 | 2.352 | 4.636 | 6.231 |
| M4 transfer | 624 | 54,054 | 0.557 | 3.451 | 7.606 | |
| M4 local 1 mm | 1,269 | 105,378 | 0.320 | 2.759 | 4.247 | |
| M transfer | 1,973 | 167,958 | 0.198 | 3.879 | 8.350 | |
| M local 2 mm | 2,342 | 196,434 | 0.170 | 3.881 | 7.391 | |
| M6 transfer | 642 | 55,524 | 0.673 | 3.073 | 16.910 | |
| M6 local 2 mm | 1,063 | 88,662 | 0.299 | 2.883 | 7.466 | |
| M6 local 1 mm | 1,436 | 118,818 | 0.263 | 2.882 | 7.254 | |

![M5 analysis grids](grids.svg)

M5 at 1 mm uses **71.3% fewer unknowns** than the previous short-wall
tensor solve. It improves opening stress but gives a larger cycle error.
It costs nearly twice the original transfer. Marking changes 15 of 25
spans, closure touches four, and their union is 16 versus 21 for
short-wall refinement. Closure adds 22 cells to 2,154. Extending the
same cuts across spans with one transfer would give 9,052 cells,
a separate count without a solve. The work change from 2 to 1 mm is
0.0352%, then 0.0150% to 0.5 mm. The 8 to 12 point change is below
1e-7%. At 1 mm the largest group displacement error is 0.282% and
opening von Mises error is 2.379%. With five global thickness elements
the opening tensor gap is 3.816% at 283,833 unknowns. At 2 mm without
initial transfer it is 4.855% at 127,239. These checks do not establish
a convergence rate, a peak stress or a runtime gain.

## Internal repeat and reference uncertainty

M6 was fixed after development, before its mechanics. It shares the
M4 topology. A 136 × 116 × 16 mm stock with two through openings has
an exact return factor of 21/32. The propagated tensor view overflows.
The [geometry audit](geo6.log) finds eight parents, 15 regular spans,
one valid solid on each side, matching boxes, volume 230,872 mm³
and zero measured Boolean differences. The recipe builds the native
model. SolidCraft supplies the verification body and independent FEM.

Clamp x=0 and apply 1 MPa towards −Z on x=L (1,856 N for M6).
Use E=210,000 MPa and ν=0.3. On M5 and M6 the comparison uses
1.5 mm probe targets plus 0.9 mm short-wall refinement, cross-checked
against the probe mesh alone. On M and M4 use 1.5 vs 2 mm probes.
The [FEM differences](sensitivity.csv) meet the 1% work and displacement
and 5% stress screens on both groups. M6 has 345,831 reference unknowns,
0.030% work difference and 2.126% opening tensor difference.

M6 at 1 mm passes the [specified checks](repeat.md). Closure adds
32 cells to 1,404. Work changes by 0.0356% from 2 mm and less than
1e-7% with 12 instead of 8 Gauss points. The larger displacement
gap is 0.252% and opening von Mises gap is 4.236%. Across all
[IGA runs and both references](fields.csv), relative volume and load
errors are below 3e-16, force, moment and solve residuals below 6e-10.
The CSV reports these residuals as ratios. Work gap and field errors
are percentages. Original prototype rows omit the changed-span count
because its counter includes unchanged spans.

The next discriminating test is a locked geometry with a different
topology that actually needs the second stage under load. Track trace
width, conditioning and fields. Curved interfaces, changes in level
and local thickness cuts remain open. No production qualification.
