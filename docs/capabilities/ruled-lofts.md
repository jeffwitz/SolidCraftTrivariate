# Capability: ruled station lofts with local collars

`stations::loft` accepts ordered parallel sections in a common rigid frame.
A contour is an axis-aligned rectangle or a certified full rational circle.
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
remain outside the admitted class. For rectangles only, `shift` explicitly
specifies the cyclic corner correspondence; zero selects the canonical one.
