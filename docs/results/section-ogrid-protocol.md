# Claim freeze — construct, do not predict, on planar annular sections

A separate, deliberately small 2D comparison in response to owner review;
not a rerun of the failed localization criterion, not 3D M3. Baseline native
feature `5d015001…` and span ledger at `ca92592f`. Known pilot geometry:
all flat bottom and top patches at constant extreme Z, 230 each. Reserve the
flat front support at minimum Y (138 patches, including the perimeter of the
bevelled lateral opening) until code commit. Selection from native planes,
not per-cell quality. Layout dimensions and arc endpoints on the Z caps and
numbers of incident 3D classes are known, no 2D quality measurements used.
Related sections, not a held-out family. Top plane ends at fillet contact;
front ends at the chamfer mouth. Do not equate any of these to the interior
3D crossing or to a slice across the bevel thickness.

* Only polynomial tensor faces with a rectangular outer rim and one simple
  inner spline loop. Cancel shared edges, retain every native inner arc exactly.
  Construct a cyclic O-grid with two radial layers, one sector per arc. Seek
  a common visibility centre from the inner loop, pair outer corners to
  angularly close ordered arc ends, distribute other stations monotonically
  on the box sides. On each connecting segment balance nearest inner and
  outer distances by bisection on a chordal guide (32 intervals per arc).
  This is a sampled equal-distance front, not exact offsets or the full medial
  axis. Use the resulting inner front and remaining outer strip, straight
  connecting edges and ruled maps; round internal and outer stations to a
  rational grid, preserve outer lines. No tuning to either score or held-out
  case. Record refusals. Do not move an input wall.
* For **both** layouts test the planar derivative on the local unit square,
  not 3D classifications. Rational control differences: bound oriented det
  and ||J||F² ≤ (50 + 1/50) det by testing all pairs of derivative controls.
  Subdivide uncertain proof boxes to depth 4 in each axis, scaling derivatives
  back to unit-parent coordinates. Zero at a corner = singular witness;
  negative determinant after orientation = invalid, missing proof unknown.
  Count singular, invalid, indeterminate and proven cap by patch count and
  integrated area (Gauss 6 in each direction). Verify incidence/inner trace
  preservation and positive orientation for new patches, independent 9×9
  derivative sampling must not contradict a pass (relative slack 1e−7);
  require area agreement to 1e−9 relative. Report interior vertices with
  valence other than four, outer corner and other boundary vertices separately.
* Go to a **local** extension only if all three layouts have no unproved
  orientation, no new singularities, ≥95% area proved at κ₂≤50, ≥10 percentage
  points improvement by cell count, no drop in area coverage, no more interior
  extraordinary vertices and ≤1.25× the original cells. Failed gates stay
  failed. Record any subset advantage, but no inference about H0, volumetric
  conditioning or mechanical error. This trial changes topology and size;
  it is not a fixed-size or fixed-work comparison.
