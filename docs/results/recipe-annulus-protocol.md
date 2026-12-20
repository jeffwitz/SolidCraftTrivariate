# J1 freeze — full, single-opening sweeps from the recipe

Claim 2026-12-20, after [J0](recipe-rails.md) at `cc3f2848`. No measurements
here. Offline fixed class and budgets only, not a production policy. One
convex, straight-sided outside loop and one regular, star-fan-testable inner
NURBS loop in an oriented cross section, swept through the full stock height.
Start from the two loops of the **recipe**, never a boundary recovered from
its volume. No crossing, partial depth, round, bevel, packet of multiple
operations or fit. Later edits must not be silently ignored.

## Fixed cohort, in order

* C1: `[−12,12] × [−12,12]`, height 8, centred circular through hole of
  radius 4. Four rotated copies of homogeneous `(1,0,1),(1,1,1),(0,2,2)`
  with XY scaled by the radius. No irrational weights or polygonal surrogate.
* Known spline challenge: **base operation only** of C5 including its through
  removal. Same frozen `feature.json` and zip digest as [J0](recipe-rails-protocol.md),
  `section.base` without downstream history. Test the complete stock minus
  that opening, not an extracted cap and not the finished C5.
* Reserve 12 eccentric elliptic through holes, i = 1..12. Same stock as C1;
  semi-axes `(4+i%3, 3+i%2)`, translation `(i%5−2, i%3−1)` of the hole
  only. Apply the same construction/thresholds. Execute after the first two
  cases and after committing both implementation and readback. Retain all
  failures. Engineering tests additionally cover ≥50 generated instances,
  transformed copies, orientation, protected stations and atomic refusals.

## Algorithm class and acceptance

Keep J0's clock policy (4, 32). Pair spans with ordered straight outer
intervals by a polar fan and assign actual corners without cutting a curve
at the exact ray intersection. Search deterministically over 2 through 8
uniform tangential intervals per chart, ray or equal outside spacing, up to
256 total volume elements per case. Two radial layers (fractional break at
1/4) and four axial layers, no interior distance-accuracy claim. The first
fully proved layout wins. No tuned placements from measured results.

Require for **each** case: nonempty rational Bézier volumes degree ≥2 in
every axis, positive weights, det J > 0 on all closed cells, **all** cells
proved κ₂ ≤ 50 in unit coordinates (stronger than 95% by volume), rank and
condition by exact bounds, at most eight bisection levels of auxiliary
proof per sector/layer. Report proof leaves separately. Complete geometric
coverage by simple nested cycles and degree, no hole closure or fold; exact
homogeneous equality on every interface with orientation and provenance,
no hanging nodes, complete boundary attribution. Check cyclic order, paired
sides, total elements, interior extraordinary edges, explicit continuity
lower bounds, deterministic byte repeat. No field or solver claim.

Independent Python readback on actual emitted 3D nets: verify all incident
traces and edge valences by exact tuples, resolve original source intervals
and wall points by independent binomial evaluation; verify the entire
circle/ellipse equation or the cubic locus by polynomial identity. Evaluate
physical derivatives, scaled Jacobian and κ₂ by SVD for diagnostics on a
5³ grid including corners. Integrate volume from tensor nets by order 12
Gauss per axis and require relative difference ≤ 1e−9 from an independent
reference: rectangle minus πab, or polygon minus the exact Green integral
of the original equal-weight polynomial spline, times height. Numerical
checks are vetoes only. Symbolic equality follows from the proven domain,
not the numerical volume. All gates required; no new default, no extrapolation
to J2/J3, no mechanical comparison or cost claim.
