# Claim protocol · transverse physical THB on the crossed cut

Frozen before THB stress measurements. Start from 15634051 and its
[archived case](crossed-localization.md), order-12 physical grid and
full-domain FEM evidence. This case is known. The second section is a
check of transfer across the part, not a new independent specimen.

* Use the original feature and job digests in the
  [FEM protocol](crossed-localization-protocol.md). Keep the native
  certified spans, load and support. No fitted displacement data, point
  constraints, smoothing or changes to the constitutive law.
* Refine physical quadratic C¹ splines by truncated dyadic refinement.
  Mark from native free-boundary curvature and grid length scales.
  Allow anisotropy in a straight sweep. Do not feed stress maps, FEM,
  probe locations, case dimensions, feature names or tuned local boxes
  into refinement. Retain intermediate and failed comparisons.
* Compare to P5 on the two original 0.5 mm profiles. Use all 2,224
  stations per profile and the original physical coordinates. For
  each require relative discrete L² von Mises difference ≤ 5%, peak
  magnitude difference ≤ 5%, Euclidean distance of maxima ≤ 0.75 mm.
  Require the same winning tip. At 1 mm require L² and peak magnitude
  within 5%. Report location separately since the primary 1 mm FEM
  position failed its convergence gate.
* On the original 0.05 mm inspection rasters report both tips and the
  displacement of the largest sample. Target ≤ 10% peak difference
  and ≤ 0.75 mm shift on each raster. These are near-wall diagnostics.
  No claim of a converged surface value or whole-part maximum.
* Also require energy within 1% of P5, relative algebraic residual and
  reaction imbalance below 1e-8, volume and area within 0.1% of the
  reference. Check the final space at two integration orders with
  profile changes below 2% in discrete L² and energy change below 0.2%.
  Report DOFs and the numerical backend. No equal-cost claim.
* Test at least three refinement depths, up to six dyadic subdivisions
  per direction subject to workstation resources. A failed gate stays
  visible. No deployment as the default on the strength of this case.
