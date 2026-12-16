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
