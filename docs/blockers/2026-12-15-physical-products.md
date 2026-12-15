# Physical products and local stress checks

Engineering follow-up to [the map-driven trial](2026-12-15-map-scaled-traces.md).
See [algorithm and commands](../capabilities/automatic-q2-continuity.md#offline-physical-coordinate-products).
The tests at 29ad6253 cover 26 cases across test_product_bending,
test_affine_space, test_trace_jets and test_trace_submodel, using unittest
discovery. The archive is local at
`~/solidcraft-artifacts/physical-products-29ad6253/`.

## Independent manufactured traction check

Take a 2 × 1 × 1 mm box split at x=1. Use E=1000 MPa and ν=0.3.
The exact stress has σxx = 0.5 − z MPa and σzz = −1 MPa, with all
other components zero. Equilibrium is immediate and compatibility follows
from the [bending displacement](../reviews/map-trace-literature.md)
with z shifted by 0.5, κ=1/E in the chosen units and superposed uniform
compression. The only data supplied to the solve are geometry, material
and surface tractions. Both base and product controls use the same
quadrature and remove six rigid modes. The oracle compares components
at 7³ interior Gauss points on each chart. These are sample maxima in
MPa. The enriched space is larger, so this is not an equal-cost comparison.

| Chart | Rule | Base error | Full product error |
|---|---|---:|---:|
| Regular | q8 | 8.55e-15 | 4.38e-14 |
| Compressed toward one edge | q8 | 0.11260 | 1.96e-13 |
| Singular rail | Duffy q8 | 0.05571 | 9.00e-7 |
| Singular rail | Duffy q12 | 0.05571 | 5.77e-13 |
| Entire face compressed | q12 | 0.04997 | 2.10e-13 |

The last case also exercises the automatic protected selection with
3.36e-13 MPa error. The other full trials do not rely on that selector.
The two-box mixed-denominator joins remain C⁰ in these solves. A separate
matched pair exercises physical first-derivative matching.

## Crossed study

Keep the previous load and q16 load integration. Compare one-sided
VM values against the conditional seven-brick-per-axis submodel at
R=2 mm, at the center and 0.1 mm below. The previous 0.1 MPa screen
still applies. Internal jump maxima are sampled at 5 × 5 points per
open face. Count displacement DOFs separately from mixed variables.

| Trial | DOFs | VM jump | Center traction defect | VM center/depth | FEM center/depth (7,098 free DOFs) |
|---|---:|---:|---:|---:|---:|
| Previous mixed q12 | 29112 | 2.450 | 0.313 | 2.460 / 2.289 | 2.063 / 2.030 |
| Local products q12 | 33924 | 0.680 | 0.131 | 1.944 / 1.836 | 2.060 / 2.028 |
| Local products native degrees q8 | 20073 | 2.436 | 0.082 | 2.390 / 1.968 | 1.716 / 1.696 |

The area RMS applied traction defect for the 33924-DOF solution is
0.0948 MPa. Its internal traction RMS is 0.0555 MPa versus 0.0546 in
the previous mixed trial. The local traction and submodel gates fail.
The richer trial has 1604 additional scalar modes, filtered from 2943
products incident on 50 marked cells. The first q8 report incorrectly
summed generalized loads as physical forces. It was rerun summing only
the translation-carrying coefficients. The solution was unchanged.

A second approach retains six combinations of omitted products, adding
18 displacement variables. It failed the existing 1e-8 algebraic gate.
The final projected residuals were 2.16e-8 at q8 and 1.46e-8 at q12.
No mechanical result from those runs is accepted. The long-range columns
also make sparse elimination expensive. Retain the failed logs.

## Separating representability from solution error

Run product_audit.py on the q12 local product file twice, once with
--protect-space to reconstruct the alternative columns without a solve.
In the load probe cell, the relative residual of the six quadratic
gradient fits is 5.60e-2 in the clamped base, 9.45e-11 with all products,
3.39e-4 after selection and 1.37e-6 after protection. These are local
least squares diagnostics. They ignore the requirement for one shared
coefficient vector across cells. Neither completeness nor stress accuracy
on the entire body follows from these numbers.

Keep the desktop unchanged. Investigate orthogonalizing the protected
directions against the existing constrained space and solving a small
bordered system via a Schur complement rather than directly factoring
the full augmented matrix. Test linear independence and backward error
before interpreting any field. No owner decision requested.
