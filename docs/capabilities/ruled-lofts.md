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
