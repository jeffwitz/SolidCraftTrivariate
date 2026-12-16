# Protocol: knot-split volume moments for the physical C¹ field

Frozen before any measurement. Branch `claude/knot-split-quadrature`,
base `b55ace58`.

## Hypothesis

The physical Q2 C¹ field needs, for every background voxel V, the 125
moments

    M_abc(V) = ∫_{V ∩ Ω} t₁ᵃ t₂ᵇ t₃ᶜ dx,   0 ≤ a, b, c ≤ 4,

with t the local unit coordinates of V. The current rule
(`physical_grid.moments`) applies composite Gauss panels on each
certified chart and bins every point into the voxel that contains it.
On a panel crossed by a knot plane the binned integrand is
discontinuous, so the rule converges slowly.

**H.** Integrating on chart ∩ knot-span pieces gives the same moments
with at least ten times fewer volume quadrature points at equal
moment error. The pieces are built as follows:

1. Subdivide each chart cell in parameter space.
2. Certify sub-boxes whose image lies in a single voxel by the rational
   convex hull of their control points (positive weights).
3. On the remaining sub-boxes, split along a parameter direction in which
   every crossing knot plane is certified monotone by the signs of the
   Bernstein coefficients of its derivative. Find one root per plane on
   each line and apply Gauss on each segment. This is a one-level version
   of the height-function approach of Saye (SIAM J. Sci. Comput. 37(2),
   A993–A1019, 2015).
4. Bin only the sub-boxes left at the maximum depth.

## Corpus

* Primary: `docs/results/tutorial-pocket` (feature.json, job.json) on the
  default grid of `physical_grid.make_frame`.
* Held out: the crossed cut in `docs/results/crossed-localization/inputs.zip`
  on its archived 21-count grid. It runs only if the primary case finishes,
  and is reported whatever the outcome.

## Rules compared

* Current rule `moments(frame, cells, q)` for q ∈ {4, 6, 8, 12, 16}.
* Split rule for q ∈ {2, 3, 4, 6, 8} with maximum depths {4, 6}.

## Oracles

* R1: the split rule at q = 10 and depth 8.
* R2: the current rule with every panel count multiplied by 8 at
  q = 10. This is the independent implementation.
* Native volume: 455.13979 mm³ for the pocket, from its README.

Each reference is accepted only if R1 and R2 agree to 1e-6 in E_mom.
Otherwise the disagreement is reported and E is measured against both.

## Metrics

* Points: volume quadrature points evaluated (`samples`), and wall time
  on one workstation run, given only as an observation.
* E_vol = max_V |M_000 − M_000^ref| / |V|, where |V| is the full voxel volume.
* E_mom = max_V max_abc |M_abc − M_abc^ref| / |V|.
* Downstream, through `physical_grid.solve(..., volume_rule=...)` at the
  default threshold:
  * the relative strain-energy difference to the solve with R1 moments;
  * the maximum coefficient difference divided by the maximum coefficient;
  * whether the set of strong coefficients is identical.

## Rejection criterion

H is rejected on a case if no split configuration reaches the E_mom of
the current rule at q = 16 with at most one tenth of its points. It is
also rejected if the split rule converges to a reference that differs
from R2 by more than 1e-6 in E_mom. Failed gates remain failed.

## Out of scope

Boundary (load) integration, THB layouts and the Rust moment kernel are
not changed. The split rule uses binary64 Bernstein coefficients in the
grid frame, which itself comes from binary64 geometry. Its single-voxel
classification uses a relative margin of 1e-12 of the pitch. It is
therefore a bounded floating-point test, not an exact certificate.

## Amendment 1 (before any metric measurement)

A smoke run of the frozen split rule on the pocket recorded only totals and
classification counts, no comparison with any reference. It sent 451.6 of
455.1 mm³ to fallback binning. Two reasons:

* A sub-box crossed by knot planes of two grid axes has no common
  monotone parameter direction when the chart is axis-aligned, as for
  extrusions.
* Depth limits {4, 6} stay above the voxel scale on these cells.

A classification run, without metrics, found that charts separable along
one grid axis carry 99.16% of the pocket volume (9 of 13 cells) and 76.67%
of the crossed-cut volume (483 of 622 cells). Separable means that one
parameter direction alone drives one grid coordinate, while the other
two coordinates do not depend on it. It is tested on 5³ samples with a
tolerance of 1e-9 grid units.

The split rule is amended as follows:

1. **Separable cells** are integrated as a product in physical grid
   coordinates.
   * Axial: the image interval is split at knot planes, with Gauss of
     order q on each piece.
   * Transverse: the certified section is a curved quadrilateral with four
     rational boundary curves. It is sliced along one transverse grid axis.
     The critical abscissas are the corners, the boundary-curve extrema,
     the knot planes and the crossings of boundary curves with the other
     axis's knot planes. Between them, Gauss of order q runs on the outer
     coordinate and on every inner segment delimited by boundary crossings
     and knot planes. The polynomial integrand needs no Jacobian there.
2. **Other cells** use the frozen parameter-space rule, with depth limits
   {8, 12} instead of {4, 6}.
3. **Point count.** For separable cells, the count is the equivalent tensor
   count (2D points × 1D points). Actual evaluations and root solves are
   reported separately.
4. **R1** uses q = 10 and depth 12.
5. **R2 on the held-out crossed cut** multiplies panels by 2 at q = 12. The
   ×8 refinement at q = 10 would need about 10¹¹ points. On the pocket,
   R2 stays ×8 at q = 10, with ×4 at q = 10 added to show its convergence.

Cases, metrics and the rejection criterion are unchanged.
