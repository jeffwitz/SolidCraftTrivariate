# Strong C⁰ coupling on a contracting layout

**24 December 2026. Continue the offline experiment.** Both widths
support a finite, strongly tied solve on a layout with no finite
propagated tensor closure. One transfer of analysis knots improves
displacements and work over uniform grids here. The original stress
screens remain unresolved. Later cubic checks support the M result
away from the edges. M3 opening stress still needs a stable reference.

[Protocol](../contracting-fields-protocol.md) at 66aee0fb9.
[Local FEM check](../contracting-fields-reference.md) at 65702d112.
Code fixed at 4993c09f0 before M3. [Final M controls](../contracting-fields-controls.md)
at cbd433524. The original work values were known. The two widths
share a topology. Supplemental checks were chosen after looking at M.

## Geometry and continuity

The [archived SolidCraft cases](../strong-coupling-fem/README.md)
measure 200 × 140 × 17 mm (M) and 200 × 70 × 17 mm (M3), each
with four openings. Host volumes are 452378.5 and 226189.25 mm³.
The prior native and SolidCraft B-rep checks measured zero missing or
extra volume in either direction. The native 16 parents, 35 regular
spans and 21 parent interfaces are unchanged. Rechecked incidence
and the exact [obstruction](../../blockers/2026-12-23-contracting-section-view.md)
from both saved graphs. Across interfaces 3, 16, 13, 4 the affine
transport returns t to 7t/16. Any positive seed produces infinitely
many distinct cuts. This rules out propagating tensor cuts to closure
on that layout. Another decomposition could admit a matching solution.

Use rational Q2 fields and the previous strong elimination. Quadratic
spacing clusters analysis knots at the clamp and opening walls. Whole
joins synchronize orientations and conflicting seeds stay uniform.
For the transfer case collect the longer side's initial knots inside
each partial contact, map them to its shorter side and share along
whole joins. Do this once. No added break crosses a second partial
contact. The remaining nonmatching traces are equated on their common
intervals. Exact rational reduction checks every identity on the saved
input before floating-point assembly. The observed lift has at most
three free coefficients per row. The elimination is global. No general
support bound follows. No mortar, Nitsche, multiplier, penalty or CAD
repartition is used. Sampled positive determinants serve as diagnostics.
The tested regular extrusion profile makes no singular-map claim.

## Original series

Clamp x=0, apply 1 MPa towards −Z at x=200 (2380 N or 1190 N).
E=210000 MPa, nu=0.3. All percentages use the designated quadratic
STEP FEM as denominator except changes between grids which use the
newer work. Compare full tensor, von Mises and displacement by aggregate
relative norms on 48 cycle probes and 156 opening probes, across two
depths. The field evaluator reproduces coordinates and identity
gradients at the probes. No peak stress is estimated.

| Final grid | DOFs | Work gap | Change | Cycle u | Cycle tensor | Cycle VM | Opening u | Opening tensor | Opening VM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M uniform | 107604 | 0.950 | 0.346 | 0.970 | 13.128 | 6.097 | 0.975 | 18.273 | 10.400 |
| M graded | 107646 | 0.934 | 0.349 | 0.964 | 12.988 | 6.145 | 0.966 | 17.950 | 10.780 |
| M transfer | 167958 | 0.094 | 0.383 | 0.073 | 8.094 | 4.251 | 0.087 | 12.154 | 6.703 |
| M3 uniform | 107604 | 0.701 | 0.278 | 0.889 | 11.006 | 7.054 | 0.797 | 12.875 | 8.357 |
| M3 graded | 107646 | 0.691 | 0.295 | 0.896 | 10.874 | 7.145 | 0.796 | 12.951 | 8.575 |
| M3 transfer | 167958 | 0.020 | 0.300 | 0.025 | 5.056 | 2.771 | 0.024 | 9.993 | 5.478 |

[All 28 primary measurements](cycle.csv) include ranks and per-interface
errors. All final work, change and displacement checks pass. Both
uniform and graded routes miss both tensor screens. M transfer misses
the 10% opening tensor screen. M3 transfer narrowly clears that numerical
limit. Neither primary opening reference passes the 5% stress sensitivity
check. The P2 to P3 differences relative to P2 for cycle and opening
tensors are 7.713% and 10.061% on M, 4.859% and 10.005% on M3.
Opening VM differs by 5.310% and 5.858%. All primary FEM work and
displacement changes are below 1% for the specified comparisons.
For interface 16 on M, transfer differs from P2 by 19.315% in tensor
norm while P3 differs from P2 by 19.208%. Agreement in global work
alone would have hidden this sensitivity.

Across all runs maximum volume and applied force discrepancies stay
below 3e-14 relative to the analytical values. Normalized force and
moment imbalances stay below 4e-10. The change from 8 to 12 point
planar quadrature on the middle transfer grid stays below 3e-8 percent.
Grids need not be nested. These checks do not establish an asymptotic
rate, peak accuracy or accuracy on arbitrary interfaces.

## Supplemental results on M

[Local FEM comparison](local-reference.csv) and [controls](controls.csv).
At 2.5 vs 2.0 mm probe sizing the opening tensor change is 6.124%,
still above 5%. At 2.0 vs 1.5 mm (276087 vs 459969 free DOFs), cubic
work changes by 0.020%, displacement by at most 0.020%, and tensor
and VM by 0.663% and 0.287% on the cycle, 4.089% and 1.915% near
openings. This last pair meets the local sensitivity criteria.

| Against 1.5 mm cubic | Work | Cycle u | Cycle tensor | Cycle VM | Opening u | Opening tensor | Opening VM |
|---|---:|---:|---:|---:|---:|---:|---:|
| M transfer | 0.198 | 0.162 | 3.879 | 2.674 | 0.183 | 8.350 | 3.361 |

Individual cycle tensor gaps in order 3, 16, 13, 4 are 5.968%, 6.310%,
3.353%, 1.415%. The larger uniform control (190638 DOFs) and transfer
(167958 DOFs) against the same 2.0 mm cubic mesh yield work gaps of
0.738% and 0.178%, cycle tensor gaps of 4.023% and 3.843%, and opening
tensor gaps of 12.774% and 8.313%. The small cycle difference cannot
rank those two solutions reliably. The larger uniform grid did not
match transfer on work or opening stresses. These additional comparisons
do not change the original protocol results.

## Reproduction

Use the archived inputs, Python 3.12, NumPy 2.4.4, SciPy 1.17.1,
CVXOPT 1.3.3, NGSolve and netgen-mesher 6.2.2608. Netgen uses
grading 0.4. The stages were run locally. The wrapper orders them for
a fresh output directory. Element ordering and rounded results may vary.

```sh
bash scripts/experiments/strong_fem/cycle.sh "$archive" /tmp/cycle-replay
```

The series names give mode, planar count and quadrature order for IGA.
FEM names give degree and bulk size, or local probe target. Work is in
N mm, fields in mm and MPa. Columns ending in _rel are ratios, gap,
change, quadrature and field errors are percentages. The primary table
reports FEM checks against P2. Additional tables use the indicated
cubic comparator. All scripts are offline. No production change.
