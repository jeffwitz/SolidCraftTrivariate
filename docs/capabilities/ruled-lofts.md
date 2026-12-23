# Capability: ruled station lofts with local collars

`stations::loft` accepts ordered parallel sections in a common rigid frame.
In the collar construction a contour is an axis-aligned rectangle or a
certified full rational circle. Other classes are described below.
Through removals correspond by explicit sketch order. Heights increase
strictly. A constant rectangular envelope can have independently changing
holes if a common tree of separating planes exists for all their swept
bounding boxes. A single collar also supports moving, resizing and changing
the outer profile. No cutting other bodies, triangulation or fitted fields.

The partition is shared across levels. Each local collar pairs four oriented
rails, either affine or rational quarters, with fixed homogeneous weights
at every level. Equal-weight interpolation follows straight generators in
physical height. Internal radial interfaces meet exactly, including partial
traces on slot walls. Interior levels are C0 knots, not new parents.

Require positive closed-span Jacobians on the stored map, exact incidence
and separate material boundaries for every height. Missing orientation or
separation proof refuses; unproved spatial condition at SHARED_MAX_KAPPA
is a separate result. No approximation on the quantized input. Analysis
admissibility deferred. Tests: `cargo test --profile iter --offline --locked
--test ruled_lofts` (50 seeded cases, similarity and refusal controls).

## Why the whole height is covered

A round rail starts on direction (-21,-20)/29 and rotates by `2 atan(t)`
over the first (bottom) side. Other sides turn by multiples of 90 degrees.
The paired rectangle traverses its edge affinely, not at angular speed.
The direction comes from the rational half-angle 2/5, not a sampled fit.
On the bottom circular rail x increases and the numerator of the second
y derivative is proportional to `80 + 252t - 240t² - 84t³ >= 8` on [0,1].
Adding the horizontal affine derivative thus preserves oriented curvature.
At a join the common circular tangent lies between the incident rectangle
tangents. Every intermediate loop is convex with turning number one. A
forced cyclic correspondence of rectangles gives parallelograms instead;
orientation is still mandatory. The shared slot tree separates holes and
keeps them inside the fixed envelope. For a single moving collar the
oriented chart boundaries sum to the outer loop minus the inner one.
A positive Jacobian makes the covering count this winding number, excluding
escape of the inner loop, overlap and voids. Contact would force a collapsed
or overlapping open collar. This argument applies separately to every
physical height. The 3D Bernstein proof also checks the shear column.

For more general loops, accept a common translation and positive diagonal
scaling at each level, verified against *every* homogeneous control and
source identity. Apply that affine change to the original L1 charts including
partial boundaries. The interpolated scales stay positive. No nearest-vertex
pairing or independent refitting. Other unequal free-form correspondences
remain outside the admitted class. For rectangle-only lofts, `shift` explicitly
specifies the cyclic corner correspondence; zero selects the canonical one.

## A shared dissection for moving polygons

For solid, simple, straight-sided profiles with the same number of corners,
use the input seam (first vertex), normalize traversal to counterclockwise
without moving that vertex and then apply `shift` in `[0,n)`. This is a
correspondence, not a closest-point search. Rectangle-only and common affine
lofts retain their original rules. Wall lineage uses the two incident design
entities in order; an auxiliary midpoint does not create another entity.

1. Between two levels every corner moves linearly. Exclude every encounter
   of a corner and a nonincident side. Use strict coordinate separation or
   strict orientation on the interval, bisecting at most twelve times. This
   rules out the first self-contact, including collapse and backtracking.
2. Find a single chord dissection valid at **all** heights. A quad on a
   closing chord leaves three shorter chains, each with an odd number of
   edges; retain a witness for each feasible chain. For odd corner count
   try a common edge midpoint. A second construction uses the vertex mean
   and all side midpoints. Both require four strict left turns per quad at
   every height. For linear motion the orientation has the sign of
   `a+b*s+c*s²` with `s=t/(1−t)`. Require `a,c>0` and either `b>=0` or
   `b²<4ac`. No sampling, singular triangular chart or fitted coordinates.
3. Oppositely oriented internal edges cancel. Positive bilinear maps and
   the simple exterior's unit winding imply coverage exactly once in the
   interior. Strictly increasing physical height separates the slices.
   Check incidence, all stored 3D spans and conditioning as above.

Changed corner count, missing seam, unresolved separation, exhausted search
or no shared regular partition refuse. This is not a completeness theorem
for simple polygons or a new treatment of holes. `cargo test --profile iter
--offline --locked --test polygon_lofts --test ruled_lofts` exercises a
rectangle to trapezoid, distorted hexagon, L, pentagon and U, 50 distinct
seeded pairs with transformed copies, a moving triangle, three levels,
independent even/odd and area oracles, replay, STEP and atomic refusal of
intermediate collapse. Set `STATION_OCCT` and `STATION_OUT` for readback.

## Moving polygons and exact circular levels

For a single solid loop one or more levels may instead be full rational
circles (one entity, zero `shift`). Keep the original rectangle/circle
route when it applies. Otherwise require the same corner count at all
polygonal levels, a strict visibility centre for each, and a common
regular partition for the contracted cores. The mixed construction is not
an arbitrary boundary match. It has no new tolerance, format or path type.

1. Clip the bounding rectangle by every directed side's left half-plane.
   Use the mean of the resulting vertices, checking its strict visibility
   against every original side. The first polygon fixes the circular
   correspondence at all levels. Rotate each ray in section coordinates
   to `x>0, y>=0` by quarter turns. With `g` twice the least power of two
   at least the corner count, choose the nearest multiple of `1/g` to
   `y/(x + max(x,y) + min(x,y)/2)`. Map that free parameter `s` to the
   exact unit vector `(1-s²,2s)/(1+s²)` and undo the turns. This chooses a
   correspondence, not an approximation of the circle or the polygon.
   Reject collisions and nonpositive consecutive crosses. The quadrant
   rule is monotone, so the accepted directions go around exactly once.
2. Between unit directions `a,b` let `T = cross(a,b)/(1 + dot(a,b))`.
   Traverse the exact minor arc by angle `2 atan(T u)` from `a`, `0≤u≤1`.
   Represent the paired straight side with the identical denominator and
   elevate both to cubic. The same weights throughout mean a generator
   interpolates **physical** positions linearly. Contract the corner
   polygons halfway to the centres and use the shared dissection above.
   Restrict the outer rail exactly at any added side midpoint. The collar
   joins this core with complete common edges; it has no collapsed pole.
3. For each pair `i<j` of Euclidean rail controls, prove the rays from the
   interpolated centre have strictly positive cross product at every
   height using the quadratic sign test above. The angular derivative
   numerator is a sum of these crosses with positive weights and factors
   `B_i B'_j − B_j B'_i ≥ 0` (strict for some pair even at an endpoint).
   The rim therefore advances strictly, cannot cross the centre, and
   keeps its original winding one. Oriented cancellation, the strictly
   positive stored Jacobians and strictly increasing height give the same
   single-coverage argument as for the polygon. Missing proofs, holes in
   this correspondence, excessive control range or inconsistent gauges
   refuse atomically. Conditioning remains separate; analysis is deferred.

Polygon interfaces are ordered by parent, side and parameter domain, not
by changing world coordinates. Edits still require unchanged incidence and
face ownership. `cargo test --profile iter --offline --locked --test
polygon_round_lofts` checks 50 distinct seeded pairs, pentagons, hexagons,
octagons, a reverse loft, three levels, transformed copies, replay, STEP,
radius edits, near misses and two regressions. Independent tests integrate
the boundary using Green's theorem and classify interior quadrature points
by ray bisection on the moving outline. Set `STATION_OCCT` and
`STATION_OUT` for independent STEP readback. These are engineering tests,
not an extension or a replay of any frozen campaign.

## Independently moving through openings in a polygon

Correspond by operation order and the authored seam of each unshifted
polygon, with a fixed corner count *per loop*. A hole may instead remain
one full rational circle at every level. Require distinct wall identities
between loops, through removals and matching contour kinds; no merging,
birth, disappearance, blind end or ambiguous wall. Existing single collars,
stationary slots and compatible affine transfers keep their own rules.

* For one round bore, require visibility of each exterior edge from the
  moving centre over each closed height interval. The first section fixes
  ordered minor arcs as above. Match their denominators on the exterior
  straight edges. Radius, centre and corners move independently and linearly.
* For a strictly convex quadrilateral stock and several quadrilateral or
  circular openings first try a sequence of separating chords. Choose
  constant barycentric coordinates on opposite source edges, independently
  for the two endpoints, so both new boundaries move linearly in height.
  Prove each slot contains its assigned polygon (the full bounding square
  for a circle) by strict interval turns, and all other openings are on
  the opposite side. Pair the four cyclic polygon edges only if all four
  quadrilaterals have four strictly positive turns throughout, or use the
  exact round collar. The separator is internal, and both parts of a split
  exterior edge retain its wall identity. This is a bounded search, not
  proof that an unsuccessful layout cannot exist.
* Otherwise put a straight square around each circle (half-side three halves
  of the current radius), filling the intervening collar with exact arcs.
  Prove simplicity and separation of the moving polygon boundaries including
  these squares, in both vertex-to-edge directions, over the whole motion.
  Join the outer circuit to each clockwise opening with a doubled bridge.
  Search for a common dissection into strictly convex quadrilaterals; one
  midpoint can fix parity, or two can add corners on the outer loop. The
  bridge and cage faces
  are unlabelled, paired internal interfaces, never new design surfaces.
* In every slice the internal oriented traces cancel. The positive maps
  count the winding of the simple outer polygon minus the openings. The
  only nonzero multiplicity is one in material. Increasing height separates
  slices. Check incidence, orientation and strict stored 3D span Jacobians;
  condition is a separate certificate and analysis remains deferred.
  Missing separation, exhausted search or failed exact storage refuses;
  a feasible dissection is not guaranteed. No tolerance or format change.

`cargo test --profile iter --locked --offline --test perforated_lofts`
exercises the trapezoid and distorted hexagon, an independently moving
polygonal bore, three levels, two seeded sets of 50 motions with similarity
copies, parity classification and an independent quadratic area integral,
source labels, replay, STEP, edit and transient collision refusals. Use
`STATION_OCCT` and `STATION_OUT` for independent STEP readback.
