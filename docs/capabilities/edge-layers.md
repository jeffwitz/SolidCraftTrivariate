# Shared edge layer planning

Capability. The interface is `edge_layers::SharpView`. The two host
adapters share the [terminal operation policy](finish-routing.md).
The native operand and storage format remain unchanged.

## Contract

Start with an audited, positively oriented, material-valid sharp
`TensorBody` and a temporary cell budget. A resolved selection consists
of full chains of sharp edges in that view. Vertex IDs belong only to
this call. The adapter must supply verified design identity before a
host operation. It may consult `regions` for the index of the design
boundary region of each exterior quad.

1. Close the parent knot grids under exact partial-interface transport.
   Identify vertices by parent parameters and declared interfaces.
   Compare positions exactly. Unrelated points are never welded by
   distance. This uses the same transient view machinery for 64-bit
   and 128-bit coefficients.
2. On each boundary span let t run along the outward face cycle and
   u and v point into the first and second face. Strip the positive
   denominators and degree factors from the rational derivatives. A
   negative Bernstein hull of (t × u) · v proves convexity. A positive
   one proves reentrance. For an identically zero polynomial require
   (t × u) · (t × v) strictly negative throughout for a smooth seam.
   Unresolved signs refuse. All predicates are exact on the stored data.
3. Count incident hexes, join smooth supports across seams and classify
   each joint. A common support fixes a mitre landing. Propagate that
   constraint along a chain and reject conflicts with centred corners.
   An end with one quad on the third support needs a transverse layer.
   For mixed turns retain one terminal sector. For a round check
   collinearity and the common half-ray of the terminal tangent and
   the continuing rim. Never cut the zero angle transversely.
4. Insert one topological layer per call. First take the least closed
   cover of the supports adjacent to single-cell creases and reentrant
   off-centre landings with valence other than two. Closure includes
   inward folds. If no such cover is needed, solve one minimum cut for
   all outstanding single-quad caps. In the cell dual, internal faces
   cost one. Force each cap owner to the source side and the rest of
   its endpoint star to the sink side. A fixed constraint costs more
   than the sum of all internal faces. Each cut face adds one hex.
   This minimises the count for those constraints in that pass only.
   It does not optimise quality or the sequence of later passes.
5. Reject a crossing, a pinched vertex link, a nonseparating sheet or
   an unexplained change in exterior face count. Flood the inset side
   of each star and clone its vertex once. Keep the original cells
   first, then oriented layer cells in sorted face order. The caller
   must place the new vertices and reclassify before another pass.

Empty, smooth, duplicate, ambiguous and incompatible selections refuse.
A failed minimum cut is not retried as an unrelated fitting recipe.
No tolerance or special model name enters the planner.

## Temporary placement

`edge_layers::fit` takes the sharp wide body, resolved edges, round
or bevel, one positive rational measure and a cell budget. A layer
may subdivide another selected edge. Continue only on a unique chain
of its vertex copies with both original boundary identities and turn.
A failed attempt leaves the source untouched.

For trilinear sharp spans with orthogonal planar supports and rational
unit normals, the section uses the rational unit circle
(1−t², 2t)/(1+t²) in a signed local frame or the straight bevel
between the same contacts. A mitre includes an axial displacement.
Require positive ordered axial separation in the common Bernstein
representation. A positive linear factor gives unit endpoint weights
without changing the curve. Use the same profile at a shared rim.
Contact parameters are interior knots of full degree multiplicity.
Extend the shared edge corrections by homogeneous transfinite interpolation.
Keep the design origin and selected crease on the split boundary metadata.

When initial corners fold, propose tangent slides of free vertices.
Differentiate the projected corner determinants on the finished
Bezier spans, including the contact intervals. Project the updates onto
the intersection of the incident support planes in an orthonormal local
frame. The iteration budget, scaled target and dyadic displacement steps
are proposal settings only. Rebuild and check from rational data.

## Cylindrical support and ordered edits

On translated circular spans, check the ruling in homogeneous coordinates
and the circle polynomial on the complete generating curve. Propagate
the signed radial normal to the section. The angular sweep transports
the section controls around the axis and blends its homogeneous correction
only between contact lines. Couple the step along a copied angular chain
and retain the arc on coaxial offset edges. Using the chord there can
invert a cell away from its corners. Non-ruled curved supports, skew
angular boundaries and unresolved sweep stations refuse. Tangential
repair is currently limited to plane-only operands.

For a new edge on a changed boundary, extract a fresh view and resolve
the new selection there. For sets explicitly resolved on a common sharp
body, `fit_separated` checks separation for every pair of edits before
joint construction. A clearance above √3 times the sum of the measures
separates the boxes of orthogonal profile and mitre offsets. Project a
complete circle conservatively unless the projection is axial. For
parallel carrier circles also bound their distance directly. With
axial gap h, projected centre distance d and radii r and R, its square
is h² + max(0, d − r − R, |r − R| − d)². Evaluate each strict inequality
by checking the sign before squaring. Complete carriers give a lower
bound even for short subarcs. Equality needs another proof of separation
or ordered evaluation. Never infer identity from clearance.

Straight and circular finishes can share a direction. Degree-elevate
homogeneous meridians to their common degree and restrict on the actual
knot intervals, including nonuniform contact stations. On a failed
orientation check with parallel cylindrical axes, retry the same plan
on a temporary copy. Redistribute the unselected intermediate points of
each monotone straight ruling between its fixed ends, including interior
points. Hold branches, selected vertices, transverse faces and changes
of design identity fixed. Compare lineage across the moving station on
each side of an angular seam. Recheck that circular stations remain
transverse. Set a common dyadic subdivision of the original contact
intervals until the longest corresponding displacement divided by the
denominator fits the smallest finish measure. The new proposal must pass
the same support, trace and Jacobian checks. The original, successful
parameterisation always takes precedence.

`tests/edge_layers/annular.rs` exercises 50 seeded annuli with mixed rim
profiles, rigid motions and rescaling. Compare integrated material with
the first moments of the two removed planar sections. Reject duplicate
and insufficiently separated rims without changing the operand. Two
versions of a history with staggered circular shoulders exercise default
placement, preservation of all three operation identities, oriented
interfaces and the signed material contribution of each profile.

## Three incident rounds

A corner with three equal orthogonal rounds of one turn uses the
stereographic quarter disk of `floor_round::rolling`. For each aligned
triad, use a square and two ruled returns. The homogeneous disk map has
bidegree at most two. Inverse projection gives an exact sphere because
the squared norm of (2uw,2vw,w²−u²−v²) equals (w²+u²+v²)².
A positive bilinear gauge normalises all four end weights, giving
bidegree at most five. Carry each meridian along the straight parts
between contact knots. Reject unequal rim coefficients before lifting
a face correction into the parent. Keep a distinct joint identity for
the three sphere tiles. No singular pole or extra corner cell is needed.
Require three support quads, complete incident rails and consistent
frames. If landings conflict or three bevels meet, check the intersecting
contact stations below. Unresolved continuations refuse.

## Named history adapter

`FloorRound::analysis_layers` takes the restored sharp body in world
coordinates, the ordered terminal finishes and the transient cell budget.
The prefix must identify each source operation. Check the signed outward
normal on planes (including cuts) or require a cylindrical side.
An extrusion side requires the operation, source sketch and exact curve
identifier. Numeric subarc indices belong to the same sketch entity.
For sketch caps check the end name against the signed extrusion and
invert the material normal on a cut. A retained planar identity may span coplanar pieces
of several tools connected by actual smooth seams. A cylinder never
extends that planar identity. Require the exact witness on a finite
segment or oriented circular subarc. Grow a chain only along connected
creases between the same two smooth supports. Missing, ambiguous,
inconsistent or repeated selections of the same segment refuse without
changing the operand. If distinct verified picks reach the same tangent
chain after a previous edit, keep the union once.
A newly exposed band and its corner tiles inherit the finish operation.
For a further selection either prove independent influence on the sharp
source or resolve again on the changed complex. The history is never
sorted by feature type.

## Admission boundary

The plan describes **connectivity**. It does not supply a radius,
a surface, or a displaced body. A corner count alone cannot decide
whether three bevels meet. True contact lines must become internal
knots, without cutting the design parents. Additional analysis cells
belong to a transient view. Require equality of oriented traces, local
geometry error at most 10⁻⁶ of the local size, orientation and global
coverage before publishing a body. The candidate checks oriented
trace identity and Jacobian sign on every closed span. Permit only the
specified isolated simple zeros at runouts below. Neither global coverage nor analysis
admissibility follows from those checks. A host trial must independently verify the live design and
selected boundary regions before solving. See the [placement blocker](../blockers/2026-12-29-layer-placement.md).

## Engineering checks

`cargo test --locked --offline --test edge_layers --test native_nurbs_body_views --test tool_intake`.
The seeded generator covers 64 boxes with independent dimensions, proper
rotations, translations, rescaling and parallel edge subsets. The expected
outer sheet count comes from the union of incident planes. Five sharp
inputs from the supplied public review exercise all edges, a cylindrical
seam, partial caps, unequal depths and mixed-turn terminations, including
transformed copies. Nine face-disjoint paths independently bound the
minimum on the unequal-depth input. Refusals include a short budget,
a non-manifold input, an incomplete turn map and conflicting selections.
The seeded inputs exercise both surface choices. The two contact pieces
on a box have an independent analytic circle or line oracle. The L
pocket, rib foot and split selection on an angle bracket exercise
shared positioning and provenance, also after rotation and rescaling.
The previous finishing operators remain available throughout this work.

The named-history test uses actual timeline exports for a transverse
opening, successive vertical and floor finishes, and a union of coplanar
pocket floors. Wrong feature, wrong sign and unknown roles all refuse.
The normal FieldCraft build retains the live body, reaction, load and
transfer checks. Its IGA source must include the construction history.

## Isolated tangent terminations

A mixed-turn contact on a continuing planar support can have a single
first-order zero on the terminal sector. For two contacts on one rim,
insert a midpoint on the linear ruling and lift the first interior
control by a degree step along the continuing plane normal. The lift
lies in the cap plane, preserves its complete rim and changes no
interface. All arithmetic here is rational. Reject ambiguous sectors,
lost contacts, and unrecognised singularities. Require the exact
Bernstein certificate on every closed span except the named vertices.
At each such vertex require a simple zero and positive inward first
terms. Retain the vertices in the analysis result. Neither successful
construction nor this certificate alone qualifies a field space.
For planar runouts use a shared transverse parameter interval whose
physical length on opposite straight rulings is at most the radius.
Halve the interval until its squared length satisfies this bound. A
fixed third of a long wall can invert the map between regular corners.
The two named exported histories and 50 seeded instances vary the
positive axis stretches, scale, rotation and translation. Check short
budgets and preservation of the source after failure.

### Dense tensor orientation certificate

On a rational Bernstein span with positive weights W, let X denote the
homogeneous spatial numerator and x = X / W. In any one direction of
degree p, W times the Cartesian derivative divided by p is a convex
combination of first differences ΔX − x ΔW. Bound each component of x
by the Cartesian pole hull. Interval arithmetic with outward rounding
then encloses all three scaled derivatives and their determinant.
A fixed affine change of coordinates can narrow those intervals. Its
orientation is checked independently by an interval determinant.

Only a strictly positive lower endpoint on the **whole closed span**
or on every subspan of a de Casteljau cover can succeed. Restriction
multiplies the derivatives by positive parameter factors. This sign
certificate needs no geometric tolerance. A nonpositive weight, a
nonfinite bound, an inconclusive hull or exhausted subdivision budget
gives no positive certificate. The exact determinant path remains the
fallback. Declared singular rails use the original polynomial test.
This certificate concerns the local map only. Closure, traces, target
surface and analysis checks remain separate.

Exercise the fast predicate with `cargo test --lib exact::regular::hull`.
The same shared tensor restriction is used for bicubic surface bounds.

### Intersecting contact bands

Where a compact landing cannot accommodate all incidences of a convex
star, continue directed contact stations across opposite edges of the
sharp complex. This completion requires one setback, one profile,
orthogonal cells with planar boundary nets and full selected creases.
The remaining core width must be positive in every direction. Refuse an
unresolved star, incompatible profile orientations, a nonpositive span,
a missing owner, an unmatched face or an exhausted cell budget. A station
exists only in the analysis copy. The original boundary owners persist.

Write q = 0 on an inset station and q = 1 on its support. Each selected
bevel retains q_i + q_j ≤ 1. Two such cuts share a mitre. Three retain the
intersection tip (½, ½, ½) as well as the simplex at the origin. Cutting
off the tip would be a different operation. Conforming quadrilaterals
come from products and barycentric subdivisions on the active strata.

For a round, lift the transverse triangle by the homogeneous vector
D(x,y) = (x(1+y), y(1+x+y), 1+y−xy). Its circular trace on x+y=1 is
(1−y², 2y, 1+y²), with no extra linear factor. The projected radius on
either coordinate axis is unchanged. At a mitre, multiply the duplicate
coordinate by the same factor as its paired numerator. The homogeneous
coordinates then coincide on the bisector. An unrelated coordinate
instead carries the full denominator.

On a three-way joint use a consistent order of support directions.
For the filled simplex x+y+z≤1, combine the xy, xz, yz disk faces at
gauges 1+y−xy, (1+z)², (1+y+z)² respectively. Remove repeated axes by
inclusion-exclusion, retaining the homogeneous origin once. Call this
polynomial B. On the fourth face take the quartic spherical chart S
below. Write t=x+y+z. Add t⁴(S−B)(x/t,y/t,z/t) for t positive and zero
at the origin. This is a polynomial of degree at most four. Each rim
of S agrees with its disk in **homogeneous** coordinates. Consequently
the correction vanishes identically on all three coordinate planes.
Trilinear substitution requires at most degree four per tensor axis.

Run `python3 tests/references/quartic_corner.py` with SymPy. This
independent polynomial form checks the four face identities and converts
the weights and the homogeneous determinant to simplex Bernstein form.
The weight range lies in [1,2] on the triangle and [1,8] on the
tetrahedron. The 10 and 455 determinant coefficients are respectively
in [1,8] and [1,4096]. This exact reference argument does not replace
the trace, sign and exterior accounting checks on actual spans.

The regression for meeting bevels checks the analytical intersection
volume on 50 seeded transformed operands. The round test checks exact
radii across a mitre and spherical cap under a rational rotation,
translation and scaling. These are engineering checks.

### Interior and exterior contact stations

For a single equal-size operation on mutually orthogonal planar
supports, classify the open cells of the exact support arrangement by
parity of the oriented sharp shell. Only true creases contribute.
The active rails must span whole sides of one chamber and have the same
material sense. A signed frame follows the support normals. A level with
more than one owner or sign, an incomplete rail, overlapping bands,
inconsistent occupancy of the adjacent chambers, a missing exterior
margin or an incomplete face pairing refuses. There is no assumption on
which feature created this arrangement.

On the filled side, use the same station cells as above. For material
on the exterior side, project the rays of a wall tile onto the active
guide planes. Split where two projections compete. The two sides of a
projected segment share the midpoint **after projection**. Store each
vertex once by exact coordinates in the common reference arrangement.
Let a projected point with homogeneous lift (X,W) connect to a point
Y of the original wall. The ruling uses (X,W) and (WY,W), so a change
of positive gauge on a shared edge leaves its full trace unchanged.
No straight chord is used to approximate an arc.

For the three-way spherical face, x+y+z=1 in the orientation of the
angular traces. Project the pair A=x(2−x), B=2y with denominator
C=1+2z+(y+z)² by inverse stereographic projection. On z=0 the planar
coordinates are the ordinary rational quarter circle with parameter y.
On y=0 and x=0 the nonzero coordinate is (1−z)/(1+z), which lifts
to the same quarter circle with parameter z. The squared-norm identity
above holds everywhere. This chart has degree at most four, with
degree five sufficient for its ruling to the original exterior.
The interior octant uses the quartic extension above.

The test oracle for eight meeting bands integrates the material
intersection of half-spaces independently on 50 poses. At each triple
corner the sum of the three triangular wedges overcounts their union
by 3d³/4. The regression checks both material senses, a partial blend
with a spherical junction, invalid radii, and the computation budget.

### Local closure of partial prism interfaces

If exact transport through opposite sides does not close, a translated
prismatic complex can still admit local closure. Require full parallel
generators and inspect all homogeneous controls, cap planes, side
identities and interface maps. Transport each knot only across the
actual shared interval. Match the counts on opposite sides by shortest
augmenting paths ending at another deficit or a free side. A step must
decrease the total outstanding deficit. Interior parameters interpolate
between opposite stations. A centre fan on the individual sections
remains available if the counts do not close. Freeze every angular end
in the tangential quality adjustment. All candidates still undergo the
same exact interface, support and sign checks. The public sharp view
and finish resolver use the same vertex numbering and budget.
The generator checks the incidence of every region over 50 rigid
motions with uniform scale changes. An incomplete interface and a
budget smaller than the required view are near misses.

When opposite counts cannot balance, match odd perimeters through
the dual graph of actual contacts. Each crossing inserts one station
on both sides of that contact. Only the ends of the path change parity.
A remaining even, unbalanced perimeter gets an inner ring and a centre
fan. Follow directed incidence around the entire rim, including sides
listed in decreasing parameter order. A common radial scale derived
from an enclosure is a placement proposal. It never certifies a cell.
A uniform subdivision with a fan remains available when the count
layout is unavailable. Degree-one generators with multiple height
intervals qualify only if every homogeneous control lies at the
corresponding translated knot with constant weight.

For an overflowing angular tensor net, propose a common local lattice
for interior and strictly tangential free coordinates. Joints and
angular endpoints are fixed. Recheck all plane, circle and profile
constraints. The optional rational clock scales quadratic control i
by k^i, with k positive. This composes the curve with the increasing
map kt/(1−t+kt). Unit radii determine k independent of the meridian
row, radius and translation. A positive linear gauge then restores
the original endpoint weights. Nothing is rounded on a conic.
The implicit circle test is exact at five distinct rational sites,
sufficient for its quartic defect. This parameterization may change
calculation coordinates. Every emitted net must still fit signed
128-bit storage, agree across complete interfaces and pass the
original closed-span checks.

### STEP surface identity

The wide exchange writer can expose a spherical face to other kernels
without changing any trivariate, trim curve or edge use. This applies to
positive-weight, single-span faces with rational centre and radius whose
control hull fits one regular spherical chart. Intersect the endpoint
normal with the opposite-corner bisector to get a candidate. Clear one
common denominator including both chord endpoints' radial sum. Require
the exact polynomial identity
`sum((X_i - C_i W)^2) = R^2 W^2` on the **whole** homogeneous net by
the shared integer product evaluator. The radial sum defines the chart
reference. A half-radius separating plane perpendicular to it excludes
both poles and the rear seam. Orient the surface by the endpoint normal
relative to the radial direction, reversing the STEP sense for an inward
patch. Keep the original rational B-spline on any unresolved predicate.
The usual STEP decimal conversion still applies. No fit or new tolerance
is involved.

The orientation test uses 50 translated, rescaled and axis-permuted
positive cases with both parameter orders. An interior pole perturbation,
a degenerate endpoint tangent, nonpositive weights and a patch outside
the safe chart retain the spline. The two mixed-chamber regressions
exercise the real writer after placement and a similarity. Compare the
resulting trimmed shell with independently generated CAD, including
both directed cuts.

### Reuse of exact reference cells

Many cells at unrelated supports differ only by a rational affine
frame. Compute the inverse of the uniform Bernstein sampling matrix
once per allowed degree, by exact elimination with an identity right
hand side. Reject a rank defect. Clear the denominators of each row
and input channel before the dot product. The inverse contains no
user data. The 50 generated round trips include mixed denominators,
every admitted order, both endpoints, and invalid input lengths.

Before evaluating a contact cell, order its local support axes and
orient its parameter cube deterministically. Keep the inner and outer
faces of a ruled cell distinct. Key a placement-local cache by all
eight rational corners in this order, the lift, its ruling and its
degrees. On a hit, transform the primitive homogeneous net in
arbitrary precision, normalize the whole net and restore the original
axis order and reversals. This commutes with polynomial extraction and
does not identify CAD features or their ownership. Retain the same
trace, support and regularity checks on each placed instance.
Use the transformed incidence and contact tests in `edge_layers` plus
the exact extraction tests in the library. Do not extend host resource
limits on account of polynomial degree.

### Incidence within the host execution budget

Share the extracted cells of each immutable parent for the duration of
incidence assembly. A candidate with the same four corners still needs
the complete trace proof and opposed orientation. Keep that proof for
the accepted pair. Co-planar affine partial faces can only meet on a
patch if their open projections intersect on every nonconstant axis.
Their extrema are corners. This rejection filter never establishes an
interface. Remaining candidates still need the exact domain map and
rational coefficient check.

A constant positive denominator permits a bilinear identity by corner
values and zero second differences along both tensor directions.
Nonconstant weights retain the general polynomial identity, including
nonconstant homogeneous gauges. For a validated nonempty interval, count
multiplicities of the contiguous interior knots before normalising them.
Both orientations map that open interval bijectively to (0,1).
A span touching only the endpoint cannot contribute an interior knot.
No tolerance, certificate, knot, domain, grade or host limit changes.

Exercise the two identities with the seeded projective tests (including
an interior-only perturbation, a varying gauge and an invalid weight),
then run the parent-interface, partial-side and layer regressions. Use
the SolidCraft guest on long projected walls with several partial
interfaces as the execution check.

### Analytic STEP support for tapered walls

On a single positive-weight span of the wide STEP view, two proposed
circular sections can also define a right cone. Each endpoint tangent
and chord specifies a section plane and a possible centre by the
perpendicular bisector construction. Require coincident axis lines,
nonzero section radii, a nonzero taper and a rational unit axis. Direct
the axis towards increasing radius. No face label enters the test.

For centre C, unit axis a and positive slope m, transform each
homogeneous pole (P,W) to the radial vector P−CW−ha and the local
homogeneous radius RW+mh, with h=a·(P−CW). A **single** common scale
clears all denominators. Require strictly positive radius and the same
angular hull margin as for a sphere. Check the full identity between
the squared radial norm and squared radius by exact power products.
The sign of the surface normal against the radial vector sets the STEP
sense. Emit a CONICAL_SURFACE with the original rational trims only
after these checks. All other cases keep the original spline.

The regression covers 50 generated similarities and transpositions,
including oblique axes and both taper signs. A perturbation confined
to the interior must invalidate recognition even with both rims intact.
For comparisons of coincident shells run each Boolean with pristine
operands or enable OCCT non-destructive mode. The first subtraction
can otherwise alter the tolerances of the inputs to the second.

## Curved planar cells and competing landing lines

A planar support may have a curved parameter boundary. The corner
triangle formed by joining its endpoints can reverse orientation even
when the surface is regular. Use the two one-sided rational derivatives
at one corner, taking advantage of the verified positive weights, and
test the resulting plane against every homogeneous control. If a
nonzero rational normal is unavailable, this path is inconclusive.

A convex chain between two smooth supports can be pinned to opposite
landing lines by adjacent quad fans. After the ordinary closure fails,
try one extra exterior sheet on either support. Take its closure across
inward creases first and discard covers that already contain both
supports. Try the smaller remaining cover first. The preliminary
displacement requests twice the usual landing width, so that even a
subsequent two-fifths clip by this new station can leave space for the
contact. Recompute the actual dihedrals and the crease identities
after insertion. No displacement heuristic authorizes an inverted span.
The original cell budget, trace checks, regularity certificates and
support checks still apply. An unsuccessful edit leaves the input intact.

The two exported regression histories exercise opposite landing
constraints and mutually perpendicular circular supports. The seeded
test changes the measure, placement and orientation, including rational
rotations, and checks all 50 fits, both profile kinds, wrong owners,
an incorrect side and a budget below the proposed construction.

## Projecting a contact along a free entry margin

A local guide can carry the same rational round or straight bevel even
when some other wall has no rational normal. Work in a right-handed
orthonormal support frame. In the shared sweep case, the sharp charts are
polynomial sections of the form (X(u),Y0(u)+v DY(u),Z0(u)+w DZ(u)).
The longitudinal clock can span many cubics. Match the stock and wall by
the recorded operations, verify the outward directions and check the
witness on the original straight segment or source cylinder. Require a
complete rail, or both monotone sides and both poles of a circular entry.

The analysis copy inserts three guide intervals between the entry plane
and the untouched interior. In the normal plane the inserted U-shaped
strip follows the existing contact profile to depth d, then the original
wall up to the guide depth. Its opposite edge attaches to the central
guide interval. Only the visible contact is tagged with the new operation.
All other regions retain their source. A straight side translates. An
entry circle dilates about its own axis. Taper longitudinal motion to zero
at the external stock planes, using the existing pole knots. Reconnect
every end window at the union of the incident physical stations and verify
the two restricted rational maps there.

For a nominal circle of radius R greater than the finish size d, reserve
half the local finish allowance in the source sweep. Normalize with an
integral multiplier to preserve source extrema. Before placement, enclose
the whole squared radius polynomial and the signed angular derivative in
Bernstein form. Account for the maximum amplification (R+d)/R at the
exposed surface. The allowance is the smaller of APPROX and the local
column bound evaluated at d. The resulting STEP follows that bounded
profile. A cylindrical source that satisfies the identity exactly stays
exact. These geometric bounds do not bound solution error.

The entry path requires a strict span certificate, complete incidence,
matching orientations and positive remaining material. Truncated arcs,
a blocked margin, incompatible face ownership, exhausted budgets and
unproved bounds refuse this path. No operand is edited. The independent
whole-complex placement stays available on the unchanged sharp input.

Run `cargo test --release --locked --test edge_layers margins::`.
The two histories exercise crossed sweeps, circular entries and an outer
rail. The seeded generator also exercises 50 transformed exact sections
with signed support permutations, rescaling, dimension and name edits.
Negative cases include wrong owners, stale witnesses and an exhausted budget.

### Partial windows and opposed entries

Use the same profile when an entry has a constant projection but varying
depth. Detect parallel fibres from the actual control net, allowing any
permutation and orientation of the tensor axes. Require equal homogeneous
weights at the two ends of each fibre. The entry and its wall must be
whole design faces of their respective charts. The orthogonal walls need
not be flat beyond the free margin. Keep the requested contact depth d.
Move the common guide inward only as far as the nearest cleared support
permits, leaving a strict gap between the guide and the contact.

A translated band can share its guide with the opposite translated band
on the same entry. A circular band must form a single directed cycle.
The homogeneous angular derivative proves orientation on every open
span. A strict separating half-plane bounds its angular change by pi.
Require a unique successor for every end, a single closed traversal and
one crossing of the positive ray with half-open endpoint ownership.
This rejects gaps, duplicate coverage and disconnected chains.

Keep the interior and its original adjacency. When a guide terminates at
a partial interface, insert its station into the receiving side and use
the same physical trace with the receiver's weights. Split the recorded
interface domains accordingly. Reject ambiguous stations, partial entries,
guards with insufficient space, unrelated walls inside a moving strip and
any failed postcondition. Keep this operation on the disposable analysis
copy. It does not turn a tessellated B-rep into an IGA operand.

Run `cargo test --release --locked --test edge_layers transport::`.
The seeded test varies 50 pairs of intersecting orthogonal bores with
translated and rescaled stock, permuted axes, both types of finish and
one to four selected rails. It compares independent integration of
the resulting homogeneous nets with the analytic overlap integral and
the volume of the removed profiles. Wrong owners, stale witnesses and
excessive sizes must refuse without changing the source.

### Regular turns paired with a circular pole

A very short abscissa handle at a pole can split a second, regular arc
into unnecessarily narrow spans just to maintain positive angular
speed. For a common cubic coordinate, first try a handle of one fifth
of `APPROX` in the normalized construction frame, clipped to one quarter
of the current interval. On failure discard the entire trial and retry
from the original endpoints with a one-quantum proposal. A strip with
no pole keeps its original proposal.

Acceptance still requires strictly ordered rational abscissae, pinned
ends, the correct half-disk and angular sign, a nonzero angular
polynomial, and the same Bernstein enclosure of the squared radius.
The radial share remains two fifths of `APPROX`. Endpoint contributions
are unchanged. A preferred handle cannot override any check. The
50 seeded paired-circle tests verify the pole and both orientations,
including a perturbed interior that must fail the radial certificate.
No element aspect ratio or convergence rate is guaranteed.

### Different treatments on independent selected rails

A selected rail carries its operation, kind and physical setback through
placement. Reserve the common guide depth from the largest setback and
compute the radial approximation budget from the most restrictive
affected entry. Use each rail's own contact and setback when constructing
the control net, including the opposite side of the same margin. The
entry slot includes its end and the material side for an open rail. A
closed entry occupies both sides. Each treated boundary fragment must
have a recorded owner and every operation must own a result. Subsequent
face loads can therefore distinguish two separate features.

This joint placement applies only where selections on the original
operand can coexist. It cannot collapse two successive edits of the
same edge into a single cut or recover a changed selection by proximity.
For dependent edits, re-resolve the ordered selections on the current
boundary or refuse without editing the source.

The transport suite above includes 50 further seeded histories with
unequal treatments. Check selected operation identity, the independent
volume integral, transformed copies, repeated selections and a final
oversize setback. During host integration also replay independent edits
on crossing tools with one or both blind ends and load the resulting
faces by persistent name.

### Exact evaluation in the host

Some admissible sections exhaust the WebAssembly budget if rational
coefficients are reduced after every product. Preserve the region, degree
and arithmetic of the proof. Only the order of the integer operations
changes.

* Omit zero terms in a frame product. Multiplication by a signed unit
  copies or negates the other rational component.
* For a rational profile on a polynomial clock of degree m, compose X, Y
  and W by the same de Casteljau recurrence in binomial-scaled integers.
  A common denominator cancels in the inequalities. If the source has
  degree n, the comparison uses degree mn for unit weights or m(n+1)
  otherwise. Require positive denominator coefficients. A larger degree
  might accept an interval previously refused.
* For the planar Jacobian, compute the two columns of W²J by integer
  minors. Carry their three scalar products, the determinant and W⁴ to
  the common bidegree (4a,4b) of the former section bound. Keep a positive
  scale per net through subdivision.

Seeded tests include dense and signed sparse axes, large controls,
reversed clocks, interval restrictions and a smaller bound than required.
The comparison uses monomial Horner composition for the curve and the
original rational Bernstein products for all five section nets. Reject
invalid dimensions, unresolved signs and degenerate weights. No change
to the precision, local deviation limit, or admission of a singular map.

### Reuse of exact contact corrections

Build angular rows once per tensor reconstruction. Their identity is the
ordered pair of vertex identifiers, the degree, the ordered station breaks
and both full homogeneous ends. The station denominator, angular map and
clock must be immutable for the duration of a reconstruction. A reversed
edge, different weights on a matching radial line, or a later change of
clock cannot reuse the same row. The cache is local to one pass.

The corner repair may move the free sites, without changing any profile,
station, trim, or angular support. Keep the profile check after a repair
attempt even when all increments round to zero. Rebuild every cell incident
to any site that moved, starting with an empty row cache. Only use this
update when spherical charts are absent. An untouched cell reads the same
eight coordinates and all the same immutable data. Invalidate the whole
construction if an update fails. All traces and regularity certificates
still run on the final parents. A rebalanced grid starts a full new pass.

Zero and unit factors in the shared interpolation utilities are exact
rational identities. Test the sparse stencil against a dense tensor product
on every type of boundary site and in the interior, over 50 seeded nets
with nonconstant weights. Also compare the native bodies and timestamp-free
STEP data before and after the change, including the cylindrical and
independent-margin tests, and exercise the SolidCraft component on large
exports. This optimisation does not alter the host deadline or any model
or geometric tolerance.

## Finishes ending on an oblique plane

Capability. A straight selected rail can terminate against the plane
left by an earlier bevel. This includes an end formed by several quads,
a continuing planar face, or landings at both ends of a later rail.
Use the named operations, both incident faces and the original witness
on the actual changed operand. Insert only the usual temporary sheets.
The diagonal remains unselected unless the design selects it.

**Exact support and profile.** A rational plane needs an oriented
covector, even if its length has no rational square root. In that case
divide by the largest absolute component. Do not use this representative
as a distance axis. The active offsets here still use perpendicular unit
normals. Evaluate the signed turn from the oriented scalar triple product.
Projection onto a normal n divides by n·n. Apply each projection on shared
points, then check every incident plane exactly.

At a planar termination let t be the direction of the straight ruling.
Map each transverse offset d to d − t (n·d)/(n·t). This linear map is
the identity after transverse projection. Thus the rational circle
or line is preserved over the entire interval, and its intersection
with the terminal plane is exact on quantized inputs. The two offsets
and zero contain the section in their convex hull. Require each trimmed
offset to stay within the same √3 times the measure used for separation.
The existing common-weight and strict axial-order checks still apply.

**Placement and checks.** A binary axis mask can freeze a mobile point on
a diagonal and invert the next cell. Start with the identity projector P
at a free vertex. For each incident normal n set w = P n. Whenever w is
nonzero, update P by subtracting w wᵀ/(w·w). This projects onto the common
tangent space independently of the order and multiplicity of the planes.
Apply it to the displacement proposals and again in exact arithmetic
after rounding. Lock profile and angular endpoints. Use physical contact
spacing for narrow planar bands adjoining projective normals.

Keep the rational trace, plane, weight, structure and closed-span
orientation checks. In particular a missing land, a folded span or
a new singularity outside the runout contract cannot be accepted by
relaxation. Map regularity and analysis admissibility retain their
separate gates. The active metric case uses the proof below.

**Engineering checks.** Run `cargo test --release --locked --offline --test
edge_layers bevel_ends`. Three fresh SolidCraft 0.63 histories cover a
boss, a pocket floor and an open entry. The generator submits 54
translations, rational rotations, axis permutations, scale changes and
measures to the same operator. Compare signed material to analytic parallel
sections using the independent control-net integration. Keep the 0.01 mm
secondary bevel, touching and overrun contacts, a stale owner and a wrong
face as regressions.

## Finishes supported by a previous bevel

Capability. On a straight selected rail the common plane and each active
wall must be perpendicular. The two walls meeting at a mitre may be
oblique to each other. Split a named edge at the **outer** delimiter.
A generated support must identify an earlier equal-distance bevel, the
two original named Cartesian faces in either order and the actual
changed region. Require both the directed normal and an exact edge
witness on that region. A sibling with the same direction is ambiguous.
Apply this dependent operation last. Preserve the single output, the
original CAD recipe and every unselected design face. Only the analysis
view may contain extra cells.

**Profile construction on quantized data.** Use an exact rational unit
vector whenever it exists. For an irrational length use the upper end of
a rational square-root interval to propose a shorter parallel normal.
The proposal precision does not determine acceptance. At a mitre let
u and v be the proposed adjacent wall normals. Solve their Gram system
for a single transverse vector m in their span satisfying
`u·m = u·u` and `v·m = v·v`. The two strips then use the same end
profile. At a terminal plane slide each offset parallel to the selected
rail as above.

**Independent check of both offsets.** For the common normal, first
wall and last plane (the second wall, terminal cap or normal to a through
station), form the matrix A with those three normals as rows. Let k be
the signed radius or signed setback. In ordinary length units the ideal
first offset has projections (k,0,0). The second has (0,k,k) at a
mitre, (0,k,0) elsewhere. A different scaling of any row is harmless.
For each constructed offset, measured projection x on a raw row g,
signed target t and corresponding column d of the inverse matrix,
require

```text
|x - t sqrt(g·g)|² (d·d) <= (B/3)²
B = min(COLUMN_RELATIVE |k|, APPROX)
```

Check zero targets exactly and require matching signs otherwise. Move
the cross term to the right and square only a positive left side. This
uses exact rational comparisons. Summing the three column errors bounds
each offset error by B, including its axial component on the cut. For a
round the two coefficients multiplying those offsets are
`2t²/(1+t²)` and `(1-t)²/(1+t²)` on [0,1]. They are nonnegative
and sum to at most one. A bevel interpolates between the same endpoints.
The bound therefore holds on the full profile and by linear interpolation
on the full ruled strip. The common positive denominator, the axial
Bernstein gaps greater than twice B and the exact cross-product checks
preserve ordering. Record the method and allowance on the affected
boundary tiles and expose the allowance in both adapters. No displacement
or stress error is implied.

**Regularity and refusals.** Apply the unchanged exact trace, support,
regularity and separation checks. If tangential relaxation exceeds net
storage, re-encode after regridding only free sites, rebuilding every
incident parent. A further overflow, uncertain land, singular frame,
non-perpendicular crease, unsupported nested identity, new non-planar
offset, unqualified triple corner or compounded approximation is a
refusal. Analysis still requires an independent host check and an
admissible map. The companion export does not edit the CAD operand.

**Regression checks.** Run `cargo test --locked --offline --release --test
edge_layers on_bevel` and the plugin's `bevel_export_tests`. Six
SolidCraft 0.63 histories cover a single diagonal, a turn and a closed
perimeter on added and removed material. The seeded generator makes
54 additional placements with permutations, rational rotations,
translations, scaling and both treatments. Compare volume to integrals
of ideal parallel sections. Check reversed names, a wrong owner,
misleading supports, malformed nesting, degenerate offsets and an
oversized tool. The paired FieldCraft command test loads the new
diagonal band separately, including at a mitre.
