# Numerical common integration of two planar trace meshes

Candidate capability in `scripts/experiments/collar_fem/overlay.py`.
This is quadrature only, not a CAD intersection operator or topology proof.
`integrate(a,b,q)` expects two audited planar partitions of the same region,
expressed in the same moving orthonormal plane frame. Each face is an
oriented regular 4×4 array of homogeneous `(xw,yw,w)` controls. A has
vertical sides, strictly increasing cubic x control sequence independent of
its second coordinate; weights may depend on the second coordinate only.
B has polynomial cubic edges (a rational strip is also possible when its
rational sides are vertical). The faces must be simple with disjoint
interiors within each mesh. The caller supplies coverage and regularity;
this numerical adapter does not prove either. The integral is invariant
under physical placement of the frame; all computations use a common
origin and isotropic length scale. The full part adapter `common` selects
contacts by the frozen bridge topology, not proximity.

Return positive physical weights and two sets of local coordinates grouped
by face pair. The third coordinate of a volume trace is restored by the
adapter. The public input meshes and the displacement spaces do not change.

* Split boundary graphs at projected extrema. Vertical edges only contribute
  endpoints. Isolate candidate intersections by simultaneous convex hull
  subdivision of the two cubic edges (40 binary levels, shared restriction).
  Retain common-edge endpoints, not all points on the common curve. Refuse
  excessive unresolved pairs. No straight chords replace curved boundaries.
* For each candidate face pair split at both sets of endpoint, extremum and
  candidate crossing abscissae. In each open strip bracket and invert the
  monotone branches, sort crossings by height, apply odd/even fill and
  intersect the two lists of vertical intervals. Integrate their actual
  curved bounds with q×q Gauss, using a cosine change of coordinate for
  endpoint clustering. Map back to both faces with bounded Newton iterations.
* Cross-check every face independently by its area and first moments from
  Green's theorem on its original edges (five-point rule for degree ≤8).
  For rational straight sides the polynomial boundary controls merely
  reparameterize a line. Relative area and normalized coordinate moment
  discrepancies divided by area must be ≤1e−5 on **each** face. Refuse
  missing faces, nonpositive weights, invalid strip axes, unresolved parity,
  unverified inversions or failed checks without returning a partial rule.
  EPS is 512 double roundoffs in the normalized frame; 16 EPS for event
  coalescing and final inversion. These are experimental floating diagnostics,
  not new geometric tolerances. Sampling and moment agreement do not certify
  every possible intersection or all stiffness integrals; narrow features,
  tangent contacts and partial coincidences can be indeterminate.

Run `/usr/bin/python3 -m unittest -v test_overlay` in the same environment
as [the Nitsche study](../results/nitsche-crossed-fem.md#replay). Fifty
seeded crossed cases plus moving-frame copies, an oscillatory cut, near
misses with nonmutation and a fine two-plane integration test. The tests
use independent area primitives and independent basis evaluation. No
mechanical claim, production route, tolerance or host change.
