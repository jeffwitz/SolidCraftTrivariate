# C5-P: fitted hexahedral pressure solve and local THB

**Claim, offline diagnostic. The numerical and refinement pilot passes. The
strong comparison fails.** This is the complete crossed part including both
openings, the perimeter fillet and the lateral entrance bevel. No tetrahedra,
prisms, replacement Q2 geometry or immersed stiffness enter the fitted arm.
It is not a qualified J5 or a U-spline result.

[Protocol `af545198`](recipe-field-protocol.md) · [replay](../../scripts/experiments/recipe_field/README.md) ·
[metrics, masks and gates](recipe-field/metrics.json) · [unaveraged stress tensors](recipe-field/stresses.npz) ·
[final displacement coefficients](recipe-field/L2q6.npz) · [SolidCore comparator](recipe-field/solidcore.json).

## What the pressure test says

1 MPa inward on the planar top only, all base components fixed, other faces
free, E = 70,000 MPa, ν = 0.33. P throughout; **not** uniform travel U.
Errors below are absolute relative differences to the independent P5 FEM,
not bounds to the continuum. Line metric: Euclidean norm of the difference
of the two sampled von Mises vectors divided by the P5 vector norm. No
translation, projection to a new contour, missing station or smoothing.

| Field | Free components | Energy N mm | Difference % | A / B 0.5 mm % | A / B 1 mm % | Solve s |
|---|---:|---:|---:|---:|---:|---:|
| FEM P5 |999087|1.894484|—|—|—|—|
| FEM P4 |593046|1.893970|0.0271|0.357 / 0.354|0.339 / 0.374|—|
| Immersed native q8 |65970|1.882978|0.6073|0.474 / 0.584|0.487 / 0.663|40.63|
| Immersed SolidCore direct 1 µm |65976|1.882947|0.6090|0.469 / 0.581|0.478 / 0.653|36.59|
| Fitted L0 q4 |168765|1.892005|0.13085|3.525 / 3.653|3.436 / 3.643|43.90|
| Fitted L0 q6 |168765|1.891999|0.13115|3.523 / 3.651|3.434 / 3.642|50.08|
| Fitted L1 q4 |216195|1.893774|0.03747|2.042 / 2.161|1.917 / 1.970|64.20|
| Fitted L2 q4 |258411|1.894339|0.00762|0.658 / 0.660|1.446 / 1.507|92.48|
| **Fitted L2 q6** |**258411**|**1.894339**|**0.00761**|**0.658 / 0.660**|**1.446 / 1.507**|**120.47**|

![Full primary profiles and details around the two P5 maxima](recipe-field/profiles.png)

* L0 fails both 3% primary lines even though energy already beats the two
  historical fields. L2 improves both lines and energy over L0 at each
  order. At q6 its energy difference is **smaller than the P4–P5 spread**;
  its lines remain worse than both immersed controls. It uses 3.92 times
  the native immersed DOF. No equal-cost win, convergence rate or general
  method ranking. Full stress tensor differences at L2: 1.552 / 1.488%
  (primary) and 2.376 / 2.260% (withheld until the L2 selection was fixed).
* P5 primary maxima 6.59937 / 6.47494 MPa at zero-based stations 1149 / 2203.
  L2 q6 gives 6.58469 / 6.50633 at 1155 / 2197: **0.304 / 0.304 mm away**,
  compared with 0.053 / 0.052 mm for native immersion. At 1 mm the L1 B
  maximum switches lobes (41.70 mm away); L2 recovers that lobe (0.110 mm).
  These internal lines do not qualify fatigue or the stress at a sharp edge.
* [Native q8 and both FEM levels](opening-bevel-fit.md) use the earlier CAD
  body (P4/P5 are meshes, not orders). SolidCore is the sketch replay
  `b448e112`, direct triangulation plus flux, not binary quadrature. Its
  metrics are copied byte-for-byte, SHA-256 `29a74be30f302a3b91e87a8826adaa8b9f43ad97eabbd390b68f85ef6faab321`.
  The four domains are close, not identical. Historical timings are context
  only. Fitted time includes mesh loading, extraction, assembly, factor and
  solve, excludes construction, estimator and probes. L2 q6 alone took
  7.65 + 79.40 + 32.87 s plus residual checks; peak 6,208,460 KiB. Reaching
  it adaptively also needs L0/L1 solves and the 13.79 s L1 indicator. Some
  diagnostics ran concurrently. No end-to-end speed claim.

## What space was solved

The [J3-R stream](recipe-cross-web.md) (raw SHA-256
`a28ec0f337f32592f09862934e68c6a9da48777cf3692d910dcff208439dcbe8`) supplies
6,574 positive regular rational maps and 18,354 matching interior faces.
Floating-point mechanics evaluates every weight, up to degree (24,8,2).
Those proofs concern the analysis geometry, not the numerical field.

On each macro, start with open tensor quadratic splines. Double internal
simple knots only for Bézier extraction. Face orientation follows the exact
corners of the audited traces. Activate finer functions only on full
supports: an entity shared by incident macros takes their minimum level.
Prolong old functions by insertion and zero coefficients covered by finer
functions at each step. Share all active trace unknowns by oriented incidence.
Coarse-to-fine traces coincide coefficient by coefficient after insertion.
The resulting THB space is nonnegative and sums to one **before** the lift.
Its simple interior knots give C¹ inside a regular macro; the original
interfaces remain C⁰. There is no physical C¹ claim across them.

For geometry F with quadratic nodal interpolant I₂F, add to each displacement
component the dot product of F−I₂F with the trilinear blend of vertex gradients.
Fit each gradient from incident vertex differences normalized by edge length.
The defect vanishes at vertices and agrees on matching faces. At a clamp,
fit tangents from fixed vertices first and the missing normal derivative
from off-plane residuals. The defect is tangential on the base, so the
normal fit cannot leak into its trace. An affine vector field recovers its
own constant gradient and the defect restores its physical values. The
lift introduces no DOFs and does not imply positive basis functions. It is
not a plain Q2 element nor a geometry fit. On these regular maps the inverse
derivative is bounded; piecewise smooth fields with matching traces are H¹
and give finite stiffness integrals. This says nothing about singular maps.

| Level | Local levels 0 / 1 / 2 | Integration spans | Free if uniformly refined | Jump RMS / largest sample MPa |
|---|---|---:|---:|---:|
| L0 q6 |6574 / 0 / 0|6574|168765|0.08579 / 4.295|
| L1 q4 |5750 / 824 / 0|12342|557223|0.06951 / 5.926|
| L2 q6 |5750 / 664 / 160|21302|2533947|0.06989 / 8.637|

L1 marks through, lateral, bevel and bottom tags. Integrate the squared
sum of outward tractions on every macro pair on its finer face grid
(3×3 per tile); give that integral to both incident cells. L2 refines the
160 highest-scoring L1 cells with stable ties. No reference probes in
selection. Re-solve globally at each step. The RMS uses total paired area.
**Maximum jump grows** on the same pair 4021/4007 near the blind bottom,
y=15 mm, L2 worst sample (16.999,15,35.240) mm. L2 places points closer to
the boundary than L1. This is neither a maximum bound nor evidence of
converged tractions; there is no C¹ cancellation like that in immersion.

## Verification and limitations

* `aba09c46` refused the first assembly: a tangential-only base fit lost the
  normal gradient in adjacent elements (affine defect 8.14194e-4). No solution
  was obtained. Repair `ebbeb597` retained that veto, same thresholds. Jump
  and probe readers `6fda7e94`, `45581ba4`; audit and archive `ccc7ea11`.
* Stacked common-resolution extractions checked `B_fine P = B_coarse` with
  zero coefficient discrepancies on 207,986 then 232,306 rows. A unit row
  exists for each active scalar column. The prolongation preserves clamp
  and all 7,992 vertex values, hence the identical lift. Conversely a zero
  lifted function has zero vertex values, hence no lift and zero coefficients.
  Positive-definite free factorization succeeded without perturbed pivots.
* All five solves: maximum affine defect <8e−13, sampled displacement gap
  <8e−18 mm, relative residual <3e−13, net imbalance <3e−14. L2 q6 applied
  −3066.947011 N and recovered +3066.947011 N. Volume 166926.145551 mm³
  versus the independent design integral 166926.145094. Every one of 8,896
  probes inverted uniquely in the numerical readback (max 8.13e−14 mm).
  L0 q4→q6 energy/primary changes ≤0.000304% / 0.00492%; L2 ≤0.000004% /
  0.000061%. These are stability checks, not bounds on quadrature error.
* This tests only a fixed conforming partition, one pressure load and a
  bounded local hierarchy. No change to production. Next: test whether
  refining high-turn wall sectors and their supporting neighbours helps the
  profiles independently of the re-entrant bottom. Preserve the failed
  equal-DOF comparison, and require fresh transfer observations.

Six mechanical tests and Ruff passed on `ccc7ea11`. `make check` passed on
that code in an isolated validation checkout. The read-only plot and report
were added after the scoring run.
`make check-published-geometry` on `ccc7ea11` also passed (255/255 replays).
