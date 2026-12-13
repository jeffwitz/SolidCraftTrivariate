# Circular pocket crossed by a transverse rectangular pocket

The stock is an affine rectangular prism. Its native history contains one
upper circular blind pocket, optionally followed by a circular fillet or an
equal-setback chamfer of its opening. Each lateral sketch is a rectangle on a stock face.
Its two side planes straddle the axis and intersect the cylinder transversally.
Both ends of its back edge must lie strictly inside the disk and between
the corresponding near and far trim events. Convexity covers the whole edge.
The cutter can stop before or beyond the axis. It must start above the stock
bottom, cross the pocket floor or lie strictly above it, and stop below the
opening treatment (or stock top). Exact events require rational coordinates on
the circle. The three orthonormal directions come from the two native
sketch frames. Source geometry, operation order, section and prior material
are verified against native history.

## Construction and geometric certificate

In a transverse section, partition the ring between the stock and the
circle into ruled sectors. Place sector junctions at both intersections,
and join those points to the exact corners of the lateral footprint. The
additional points that connect to corners of the stock are obtained by
rational restriction on the circle. Six oriented Coons charts tile the
disk: two sectors separated on the transverse floor plane between the
contact ordinates, and four surrounding caps. Shared arc endpoints have
unit homogeneous weight after exact degree elevation and multiplication
by a positive linear factor. The parameter maps of the two uses of each
curve agree, including orientation.

Extrude this arrangement across the sorted event heights. Omit a prism if
either request removes its interior there. Thus the volume of overlap is
removed exactly once; the retained part of the old floor and both portions
of the intersection contour are design boundaries. At the top, revolve the
exact quarter-circle meridian of the old fillet about the old pocket axis.
The ruled maps meet the original outer stock planes. The rational
parameter t of the meridian runs from 0 to 1, with

    rho(t) = R + d * 2 t² / (1 + t²)
    z(t) = z_top - d + d * 2 t / (1 + t²)

for fillet size d. The resulting torus portion is the original physical
fillet. Its patch partition and persistent parents change. Geometric data
for the original pocket and its treatment are never read from a STEP
reconstruction.

The exact Bernstein determinant checks admit boundary zeros only at the
declared cap corners and the top rail of a filleted sector. No interior
fold is admitted. Every shared volume face must have a unique matching
orientation and identical parametrized traces. Unexplained exterior faces
refuse the operation. The stock and cut identities are supplied by their
design definitions. This geometric qualification does not assess an
analysis space on the resulting charts.

## Certified approximation at a nonrational crossing

The ideal plane/cylinder vertex can have an irrational Cartesian coordinate.
The shared contact is then a rational point on the *original* circle under
the [circle contact contract](transverse-circle-contact.md). Each inclined
cutter side connects that point to its exact sketch ordinate at both the
stock entry and the transverse floor. Between an anchor and the event the
side is a ruled plane. At fixed x its departure from the requested plane is
a linear fraction of the event's y displacement, hence at most the certified
event error. Above and below the cutter's vertical interval no modification
to the physical material is made. The cylindrical and filleted surfaces
retain their original profile. Both adjoining material charts share their
whole interface. Positive weights, exact coplanarity and the two anchors
are checked before attaching the sketch entity identity. Such side regions
carry the rational upper bound in millimeters in their metadata.

For the centered radius-1-mm witness with ordinates ±1/2 mm the half-angle
parameters are ±11/41, with unit circle coordinates (−780/901, ±451/901).
The vertical discrepancy of either cutter side is exactly 1/1802 mm, below
APPROX. Between the two exact anchors its lateral error increases to
1/1802 mm at the shared event and decreases to zero. This scope permits a
correction along the two cut sides. It does not certify compact support in
a smaller, prescribed neighborhood of each vertex.

The cut has length L, height H and side-ordinate deviations bounded by
δ₁ and δ₂. Cross-sections at each x and z then bound the volume of the
symmetric difference of the two cutter tools by L H (δ₁+δ₂). Subtracting
these tools from the same existing stock can only reduce that difference.
For L=4 mm and H=0.75 mm this bound is 3/901 mm³. Identical solid volumes
are only expected when all trim events are exact.

## Refusals

A radius that reaches the boundary of the stock, an unsupported treatment,
unrelated earlier removes, a nonrectangular crossing profile, an incompatible
depth or ordering of heights, an unrepresentable event, or a failed
certificate refuses atomically. The previously qualified disjoint profile
operator remains the first construction attempted.

## Bounded-trim reception

On implementation `f40e88c1`, the section with radius 1 mm and half-width
0.5 mm produced a valid body and native STEP. The frozen generator at
`5e3b4417` exercised 50 rotated, translated and scaled solids, including
mixed rational and irrational contacts. All 50 passed the body checks and
the four orientation witnesses passed the STEP shell check.

The actual compact-pocket desktop history and the transverse sketch with
four line entities produced 59 parents and 118 exterior regions. Six cutter
wall regions carry the certified event bound 58/78351 mm. The independent
OCCT Boolean comparison read one closed valid solid, zero additional material
and 0.00142452123117 mm³ of missing material, below the 3/901 mm³ bound.
The candidate native body and its split-edge STEP have respective SHA-256
digests `0f009b4edf1ea320f81b5851f2dc6fad4fea234f33284a13392be7fc64c60fb7`
and `f9d856463c66c28e6cd4ed417fc450caba27faf522a571ace65c8c1063fef5cb`.

Reopening the stored feature reproduced the cached body. Updating the
antecedent pocket depth to 13/8 mm or its opening fillet to 1/32 mm gave
exactly the same body as directly building the revised history. A depth
of 3 mm fell outside the crossing contract and preserved the old revision.

Run `cargo test --profile iter --locked --offline --test transverse_profile_cut bounded_crossing_side`
and `cargo test --profile iter --locked --offline --test transverse_circle_contact`
to repeat the generated and independent point checks.

## A rectangular parent in a connected stock

A pocketed rectangular arm may belong to a larger stock. The prior native
history resolves the original pocket to exactly one stock parent. The
lateral entrance must belong to this same parent, whose stock sides are
complete rectangles in the sketch frame. The old pocket and rectangle
must meet the existing crossing predicates. A single-span neighbor face
or a union of whole Bézier spans may participate in a partial interface.
Each replacement subface must have an exact affine parameter overlap
with the correct original neighbor region, and its rational traces and
opposed orientations must agree. Full boundary coverage is checked on
the reassembled connected body. Other parent data, boundary identities
and unaffected interfaces are retained.

A target face divided between a neighbor and an exterior design face lies
outside this first connected class. An entrance on a second parent, a
cut through two stock parents, unrepresented partial spans, and edited
embedded edges on the target refuse transactionally. Exact and bounded
circle/plane events use the same local operator as the isolated arm.
See the [native L demonstration](../reviews/connected-crossing-profile/README.md).

A bounded contact can require a homogeneous control net outside the native
i64 range as the stock scale increases. This is a checked capacity refusal.

## Local axial partition

The compact constructor sweeps each planar chart over the maximal axial
intervals on which it is both present and straight. A circular opening
fillet uses a separate interval for its rational meridian. A rectangular
cut interrupts only the chart columns whose material it removes. The
circular floor ends the core columns. Other columns remain continuous.

The planar footprint determines the ordering and orientation of adjacent
sides. For two neighbouring columns the constructor intersects their
physical height intervals and maps each overlap into the two parent
parameter domains. The result can be a partial rectangular interface.
Single-sided intervals are classified against the original design faces.
The certified positive map, orientation and exact trace checks also apply
to the new partition. A unit-height footprint used for incidence is
temporary. No common axial refinement is stored in the design.

The 50 seeded comparisons in
`compact_crossing_preserves_the_layered_maps` exercise exact and bounded
circle contacts, unilateral width changes, four entry faces, translated
and scaled stocks, and optional opening fillets. The reference is the
previous layered construction. The test compares complete homogeneous
control nets after exact affine restriction and checks the native STEP
shell on the first four cases. For the connected L stock it separately
checks the unmodified neighbouring parent and the native shell.

## Opening chamfer replay

For equal setbacks d, the radial meridian is the straight segment from
(R, top − d) to (R + d, top). The arc weights are retained on both ends.
The inner face is a cone and carries the original cap_chamfer lineage.
The side cut must terminate strictly below this band. The determinant
certificate for the chamfer permits no singular contact rail. Unequal
setbacks are outside this contract. The 50-case seeded crossing test
checks both endpoint radii and heights on every conical sector, compares
the restricted homogeneous maps and checks STEP on four orientations.

## Local stock contour after the compact crossing

A complete top or bottom stock perimeter may receive an embedded fillet
or chamfer after a compact crossing with a treated opening. The initial
ruled sectors connect the opening directly to the outer walls. Their lip
spans have a linear outer trace but no plain extrusion. Reducing the tool
size alone cannot restore this prerequisite of the cap operator.

When that detection fails immediately after the crossing, verify the
compact operand by exact replay. Insert a peripheral band of ruled
quadrilaterals, with the box edges inset by twice the requested radial
setback. At the two mouth junctions use the midpoint of each actual
anchor-to-event connector. Both halves stay on its original line even
for bounded trims. No additional approximation is introduced. Test
clearance against the opening, certify the oriented band and inner
charts, and validate their shared traces. The old disk stays unchanged.
The annulus changes radial support but retains its circular and toroidal
or conical boundary. The outer columns span their own material intervals.
In particular, the opening lip's axial split terminates at a rectangular
partial interface. Only the derived analysis grid propagates this split.
Apply the standard cap operator and its regularity checks to the band.
History records a topology edit using the existing cap operation.

Refuse a mismatched prefix, insufficient space, fold, uncertified map or
unrepresentable homogeneous net. See [selective stock edges](selective-stock-edges.md) for individual sides.
This does not admit the interrupted floor or edges inside the transverse passage. Mechanical
admissibility of the resulting maps requires its own checks.

Run `cargo test --profile iter --test transverse_profile_cut isolated_stock`
for 50 translated, rotated and scaled histories, including exact and
bounded events, opposite caps and atomic refusal. For an independent
volume check on a rectangular stock of perimeter L, the removed volume
is L times the integral of the inward offset minus four times the integral
of its square. For an equal chamfer of size d these integrals are d²/2 and
d³/3. For a fillet they are d²(1−π/4) and d³(5/3−π/2).

## Local perimeter at construction

For a single rectangular stock with a treated circular opening and an
intersecting transverse rectangle, the SolidCraft adapter requests
`set_local_transverse_profile`. In the local-perimeter-v3 validation
context it isolates the exterior during construction. The width is the
smaller of the pocket radius and half the minimum clearance from the
treated opening to the stock. The trim events retain their existing
midpoint split along the actual bounded cutter wall. The opening's
axial break stops at partial interfaces with straight peripheral columns.
Cuts through those columns still create real external edges. There is
no promise of a single STEP face per wall. The existing chart orientation,
coverage, trace and approximation checks still apply. Insufficient
clearance or invalid charts refuse construction. No solver admission is
implied. Layered v1 and compact v2 histories retain their original
construction on replay. Connected stock and disjoint cuts retain the
existing construction. Test `local_perimeters_after_crossing` covers 50
seeded stocks and checks exterior axial spans before editing.

## Stacked openings in the compact partition

Consecutive rectangular cuts can enter the same cylindrical pocket from
the same side with the same transverse interval. Depths can differ.
Axial intervals must be strictly disjoint, in any insertion order. Touching,
overlap, changing the entry direction or the transverse interval, and
inserting a cut after a stock edge treatment are outside this construction.
The previous partition must reproduce the input body before the edit.

Sort the intervals by height. At most one crosses the pocket floor.
Only that cut sets the back edge of the disk partition below the floor.
Above the floor the back edges are already in the void. For a displaced
floor cut, rational half-angle cosines allow an exact quadratic arc with
unit endpoint weights by projective reparametrization. Other arcs retain
the endpoint-normalized cubic construction. Storage and map checks still apply.

When homogeneous integer conversion overflows during compact column
construction, retry the same partition with a different speed on its arcs.
For a rational unit direction write the half-angle tangent as p/q.
Then the complex direction is (q + ip)²/(q² + p²). For successive
endpoints with half-angle pairs A and B, use the absolute real part of
B/A as a scale, adjusted by powers of two and small rational factors to
keep the final weight close to one. The positive scale λ multiplies
quadratic control i by λⁱ. This substitutes λt/(1−t+λt) for t.
A positive linear homogeneous factor restores unit endpoint weights.
The shared trace changes parameter identically on both sides. The
interior maps are rebuilt and checked again. No additional boundary
approximation is introduced. This is a bounded construction strategy,
without a guarantee of minimal integer coefficients.

Keep one continuous column per material run, with partial interfaces to
uninterrupted neighbors. Match exposed subfaces to their source sketches
by their exact axial interval. A subsequent stock perimeter fillet or
chamfer can use the exterior collar without propagating through the core.
The original trim tolerance applies separately to each opening.

Run from the repository root with an existing writable output directory.

```sh
export SCT_WINDOW_OUTPUT="$HOME/solidcraft-artifacts/multi-windows"
mkdir -p "$SCT_WINDOW_OUTPUT"
cargo test --locked --profile iter --test transverse_profile_cut windows -- --include-ignored
uv run --with cadquery-ocp-novtk python3 tests/references/check_stacked_windows.py "$SCT_WINDOW_OUTPUT"
```

The seeded suite requires all 64 two-window edits with subsequent cap
operations, including the 12 former storage failures. The independent check compares four three-window STEP exports before the
stock cap edit to OCCT solids by both Boolean differences. The exact cases
allow numerical integration error. The bounded cases allow the volume of
two tapered side strips at the geometric tolerance. Native replay and STEP
export after the cap are separate checks. No mechanical qualification follows
from the geometry tests.
