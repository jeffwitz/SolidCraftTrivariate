# J0 freeze — disposable rails from quantized recipe curves

Claim, 2026-12-20. Base `ee959e6a`. No result in this commit. This is a
**curve** test, not a reconstruction of the crossing or of the bevel.
The brief orders J0–J6 but gives no row definitions for J0/J1. Here J0
means source rails before interactions; J1 is a separately frozen swept
annulus. These are experimental budgets, not production decisions.

## Fixed input and controls

* Only `feature.json` in [inputs.zip](opening-bevel-fit/inputs.zip), SHA256
  `e55c9026f881becd3771a49cc1960129182cbe252902bb19794a61227895dc68` for
  the zip. Use `section.base.operations[0]` then `edits[0].request.profile`.
  Only the ordered `nurbs_entities` and their identities enter. No fitted
  rails, old stations, surface nets, existing partition, mesh, or FEM results.
  Report the two loops separately, retaining all source entity boundaries.
  Both are known examples. No hold-out status for either.
* Reserve a new deterministic challenge, not for tuning: for i=1..16,
  take the four quadratic quarters (rotate `(1,0,1),(1,1,1),(0,2,2)`
  in XYW by quarter turns), scale x,y by `i+2, i+3`, then multiply each
  homogeneous control j of each quarter by `(2+i)^j`. Source parameter
  speeds are deliberately unequal. Execute after the two known loops and
  after committing the implementation. No retries on a failed gate.
* Compare each rail on a normalized unit interval to the source with its
  original affine clock. The endpoint speed ratio is a **lower** bound
  for the old maximum/minimum, not its value. Do not rank non-tight bounds.

## Test and gates

Use exact homogeneous restriction, positive rational Möbius maps, and if
necessary piecewise charts. No physical refit. Internal chart/proof splits
are **not** new design events. For each curve report number of charts, map
parameters, source intervals, duration and rational speed-squared bounds.
At most 32 charts per entity and a certified ratio ≤4 **both** per chart
and over each complete re-clocked entity, including one-sided speeds.
Bound the rational squared norm by Bernstein convex hull on closed charts.
Reject missing evidence, zero speed, open cycle, lost provenance, an
altered endpoint or an exceeded budget. Require deterministic replay.

Independent Python rational oracle: verify contiguous source and clock
coverage, projective equality after the recorded fractional-linear change
by direct binomial evaluations at more than twice the source degree
(positive denominators, polynomial identity), independently recompute
endpoint speed, check derivative witnesses on all charts, and verify
whole-entity bounds from durations. A witness can disprove but not prove
a speed bound. All gates required on both cohorts. Also exercise ≥50 seeded
inputs, motions and scaling, protected events, removable knots and atomic
near misses as separate engineering tests. No comparison to an inherited
kappa, material coverage, collision, meshing, CAD, field or solve claim.
