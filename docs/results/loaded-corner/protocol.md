# Claim protocol · load the second closure stage

Freeze before mechanical runs, base 2d5233faa. The [prior
construction](../local-leaves/closure.md) completed extrusions in one
strip pass. Test whether a case that actually invokes the second stage
retains accuracy and reasonable conditioning. Offline only.

## Selection and comparisons

Five single-U placements screened on geometry, with lower left
(17 + 4i, 15 + 3i) mm for i=0..4. Take the first two, the only ones
with tensor view overflow. [M7 and M8](../../../scripts/experiments/strong_fem/independent.json)
have a single opening instead of the earlier two to four. M7 is
development and M8 the same-topology internal mechanical holdout.
Both geometries and closure counts are known. Lock both before solving.

The prior recursive bisection only needed one strip pass on both.
For an independent sizing test keep the six-subdivision transfer and
marking target, but split each starting leaf in one operation. Use
ceil(mean opposing length / target) equal intervals along each axis
of an affected leaf. This permits neighbouring counts other than powers
of two. Preserve the native geometry and the same exact trace elimination.
Require two modifying passes, positive map, exact coverage, nesting and
affine reproduction. Report initial, marked, after strip and final counts.
Keep the original ordered transfer grid for tie breaking.

- Compare hybrid 2 and 1 mm, with 8 planar Gauss points and 3 equal
  thickness elements. Check 1 mm at 12 points. At 1 mm also run repeated
  strips on the identical marking, plus the old recursive marking and
  hybrid closure. No weak coupling. Record cap refusals.
- For each 8-point run report extraction width and estimate the spectral
  condition of the bending-reduced clamped stiffness after symmetric
  diagonal scaling. Use largest and inverse-largest eigenvalues with
  deterministic start, relative eigenpair residuals below 1e-5. This
  diagnostic concerns this basis and symmetry reduction. Flag more than
  tenfold worsening against either 1 mm control for investigation.
- Rebuild in SolidCraft CLI. Check one valid solid each, matching boxes,
  relative volume within 1e-6 and zero measured Boolean differences
  against native STEP. Inspect the oriented cycle exactly. Use the same
  [load and screens](../local-leaves/repeat.md) with E=210000 MPa,
  nu=0.3, clamp x=0, -Z traction of 1 MPa on x=L. Use independent cubic
  FEM on the actual host STEP, 10 mm bulk, 4.5 mm walls, 1.5 mm probes
  with and without 0.9 mm short-wall refinement. Use the finer reference.
- Keep cycle and opening probes. Add a separate group in every active
  second-stage leaf **before** its completion in the 1 mm hybrid. Use
  local (0.413,0.587) at the same two depths. Freeze physical points
  for all runs. Check all three groups by relative aggregate norms.
  Require FEM differences <=1% displacement and work, <=5% full tensor
  and von Mises. An unstable reference leaves its result inconclusive.
  For 1 mm hybrid require <=2% work and displacement, <=10% tensor and
  von Mises, <=1% work change from 2 mm, <=0.1% quadrature change and
  <=1e-6 volume, load, force, moment and solve residuals. Record all
  misses and both controls. No peak, rate or general coverage claim.
