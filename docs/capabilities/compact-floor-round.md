# Fillets and chamfers on an extruded floor in the original parents

Capability · Offline construction on the audited wide body. The caller supplies
a floor design face, a fresh operation identity and a positive rational radius.
The function returns a new body. Its input remains immutable.

## Paired strips

Start with a valid, consistently oriented sharp two-level extrusion with one
common base. The local height direction is the third parameter, parallel to
a signed coordinate axis. An incident floor strip is linear in its radial
parameter. Either lateral axis can be radial. Straight spans may be
degree elevated inside a quadratic chain. A straight axial generator may
already have interior knots if the height is affine at those stations.
The floor and wall partners must each form a closed oriented loop. A
design floor selects one connected recess. A bore can continue through
its centre. Partial matches and reversed contour directions are allowed.

Transport the offset and rise to coincident corners of adjacent parents.
For a hanging corner in a straight cross section use the affine position
on the supporting segment. Keep the floor station fixed on other recesses.
Recheck every oriented interface after continuation. Any mismatch rejects
the complete edit. The parameterization of a neighbouring tall parent may
change even when the exposed surface stays fixed.

Orient the pocket to the left along the contour. Require a smooth convex
chain of segments with rational unit normals and separated quadratic
Bézier arcs with exact circular supports. The radius must fit the depth,
curvature and available floor strips. Refuse ambiguous levels, unsupported
directions, interrupted chains, sharp turns, multiple treated sides of one parent, prior
embedded edits, exhausted strips and missing or reused identities. Refuse
a failed structural, orientation or strict determinant check. The certificate
currently needs extracted controls that fit signed 64 bits even though
the native parents use 128-bit storage.

## Junctions on two-level floors

If a smooth paired strip is unavailable, recover walls from actual lateral
interfaces and exposed traces incident to the named cap. Use every span's
oriented normal. A straight side constrains the normal projection, an arc
constrains both coordinates. Two straight constraints determine a common
miter. This is the intersection of the two profiles, with a possible sharp
crease between them. There is no implicit ball patch. The entire meridian
then belongs to the tall side. The low cap stays flat. An internal sloping
section falls by at most half the available base thickness. No new parent
or interface is introduced.

Solve shared rational trace constraints, in deterministic control order,
at five stations per common interval for quadratic or linear contours.
After clearing the two denominators the degree is at most four. The final
exact oriented interface audit is mandatory. Reject incompatible offsets,
missing wall spans, exhausted arc radii, collapsed lines, folds and
unproved determinant bounds. This path permits the isolated simple zeros
specified in [parent analysis](parent-spline-analysis.md). A local determinant
test alone does not certify global material equality. Check the rebuilt host.
The named rectangle and mixed recess tests include rigid transforms, scaling
and reversed storage. Seed 20261228 defines 50 rectangular junctions for
the generated test, separate from the named replay.

## SolidCraft history

FloorRound splits the contiguous terminal sequence of active automatic
fillets and equal-distance chamfers from a private timeline. Use literal
positive lengths converted to rational millimetres by the
[shared timeline reader](solidcraft-column-timeline.md). Re-expressing a
size in a supported unit must not change its physical extent. Reject
unknown suffixes and values beyond the local geometric limits. Fillets
require automatic turn and keep-edges
overflow. Rebuild the sharp prefix with the ordinary column operator.

For each named edge require unambiguous ownership of one upward design
face by the two incident operations. Verify the cap and wall roles, then
the exact 3D edge witness against the appropriate segment or circular arc.
The directions of Cartesian wall names must agree with the tool normals.
A missing witness is admissible only when the matching wall carries the
whole tangent loop. Walk shared endpoints with the same oriented normal.
A sharp turn terminates propagation. Select adjacent edges together for
a common miter. Separate operations may not reuse a wall. Only the incident plane rule below permits meeting a previously changed vertex. Reject a selected region that straddles a
sharp turn. A new edge created by an earlier fillet is outside the contract.

Resolve every operation on the immutable original complex and check every
accumulated prefix. Build all affected traces together, including disjoint
floors at a common height. Keep an individual operation identity, profile
and size per treated wall. A bevel has linear inset plus rise equal to its
distance, represented rationally with the same height weights as the round.
The maximum requested size fixes a shared station only. It never replaces
the local size. Refusal returns no partial body. Validate the rebuilt host
against the result before analysis. No silent fallback to a sharp model.

When two round ends bound an untreated span, add an internal knot at
its midpoint before resolving heights. A free middle rise avoids imposing
a zero vertical derivative on the entire free edge. Recheck both sides
of the knot with the same determinant and trace requirements.

The two-argument compact_floor example takes a saved timeline export
followed by an output stem. The six-argument form still consumes an
audited sharp body and a full floor selection. Use the named tests
public_ordered_finishes and public_separate_annular_edits for transformed
histories, distinct distances, partial chains, repeats and ambiguous picks.

## Incident plane in a later operation

Recover the independent setback construction from selective stock edges
on the common height of a recess. The first operation must be a symmetric
bevel. Require two terminating straight spans making a convex right angle
inside the recess. Require a witness on the surviving edge, strictly beyond
the first setback. A later bevel or round may reach at most that setback.
When operations meet, any rounds must share the smallest selected size.
The names of both operations survive. No tolerances are consumed.

For a bevel of size b, the inward displacement at height h is
max(b − h, 0). Collect the positive break heights in order. At each,
solve the same coupled trace equations with the remaining displacements.
Interpolate linearly between successive upper stations. On the first
band at a round contact, use the round's exact quadratic height controls
for both faces. The adjacent plane then satisfies inset + height = b
identically. The first band uses its own height even inside unselected
blocks. Each named face stops at its own knot. The CAD partition remains
unchanged. The mixed contact can have a certified isolated vertex.

Run the named public_ordered_bevel_corners test for material-side plane
and circle equations, a rotated and scaled copy, and atomic refusals.
Seed 20261228 defines 50 additional cases in generated_ordered_bevel_corners.
The directed OCCT checks used two bevels of sizes (1,1) and (2,1) mm
and a bevel followed by a round with the same two size pairs.

## Rolling across a prior round

Replay the ordered terminal history from the sharp parent complex. Resolve
both names and verify a surviving witness on the second edge. One incoming
round R can meet one smaller positive treatment S at a convex right angle
in the recess. Equal radii are also admitted for two rounds. Require a
tensor floor and complete orthogonal wall strips in the local frame with
two levels, bilinear footprints, constant weights, adequate clearance and
common interface maps. Reordering parents or reversing a legal local axis
does not define the tool order. Reject a lost witness, multiple turns,
non-tensor supports, S > R or the collapsed cone apex at S = R.

Take distances x and y into the recess from the respective planes and
height z from its floor. For the second round use the meridian (y,g)
given below with r = S. For a bevel take y = S(1-v), g = Sv. Sweeping
this profile over the old round gives

```text
x = R - (R-g) 2u/(1+u²)
z = R - (R-g) (1-u²)/(1+u²)
```

This continues onto both the upright edge and the surviving floor. The
turn is respectively a torus or a cone. At equal radii the meridian
description would collapse a whole trace at the pole. Instead map a
partition of the octant disk by inverse stereographic projection. Split
the outer quarter circle at (3/5,4/5). The three charts meet along
shared homogeneous curves. The new sphere and all three cylinders have
the same normal along their common arcs. The cone retains sharp seams.

Within each knot box, cleared coordinates have degree at most two on
the lower chart and four along a moving wall or meridian. The wall
extension is linear in its transverse coordinate. Exact tensor Bernstein
interpolation at degree plus one distinct rational stations per direction
is an identity by unisolvence. No fitting tolerance is used. Retain the
parent and interface identities. Split only boundary ownership at the
setback and return stations. The new return and corner belong to the
later operation. Recheck traces, orientation and the span certificate.
An isolated simple vertex is recorded individually. No automatic
authorization of analysis or replacement of a host operand follows.

Run `cargo test --locked --offline --test compact_floor public_`.
The rolling test checks the implicit equations in rationals in two frames,
ordering, and immutable refusal. The separate generated_rolling_corner
test defines 50 cases with seed 20261228. It was not run in this review.
For the three terminal histories (two unit rounds, a round of two then a
unit round or a unit bevel), the host STEP and exported STEP each gave one
valid solid in OCCT. Both directed material differences measured zero.
The five parents and eight joins survived. There were respectively 28,
31 and 31 CAD spans and two, three and three isolated simple map zeros.
These comparisons are checks on the named histories only.


## Geometry and regularity

For inward offset and height above the floor use the meridian

```text
(d, h) = r ((1 - t)^2, 2 t^2) / (1 + t^2)     0 <= t <= 1
(d - r)^2 + (h - r)^2 = r^2
```

At the floor the tangent is horizontal and at the wall it is vertical.
The old internal partition meets the new boundary at t = 1/3, hence at
(d, h) = (2r/5, r/5). This moves the internal seam away from both lines of
tangency. Insert the radial break on the low side and the height breaks on
the high side. Use the same homogeneous endpoint on both strips. Transport
the profile along the linear or circular supporting curve. Each resulting
round region carries the operation and its source face. The remaining
floor and wall keep their design identities and have smaller domains.

* Geometry uses rational arithmetic on the supplied quantized body. No
  approximation budget is consumed. Check the original interface records
  on the common refinement, including orientation. Global coverage depends
  on the admitted source and support topology. The external material
  comparison is a separate check on the public example.
* The smooth paired-strip map requires a positive Bernstein determinant certificate on every
  closed extracted span. This construction needs no singular contact rail.
* Analysis remains experimental. The desktop path must still refuse an
  unsupported native treatment. A boundary between fixed and free faces
  may produce an unbounded stress even on regular rounded geometry.

## Replay

From the repository root, use a fresh output directory.

```sh
cargo test --locked --offline --profile iter --test compact_floor
work=$(mktemp -d)
cargo run --locked --offline --profile iter --example wide_columns -- \
  tests/regressions/closed_arc_columns/cases/blind_obround_slot.export.json \
  "$work/sharp" --placed
cargo run --locked --offline --profile iter --example compact_floor -- \
  "$work/sharp.body.json" 'composite/feature-2,feature-3,feature-4/end' \
  feature-5 1 1 "$work/compact"
```

Seed 20261227 covers 50 generated slot instances with changes of outline, radius,
scale, translation and axis orientation. Check against the independent
distance to the slot spine on each treated region. The named test also
checks refusals, immutability, reload and STEP export. On the public slot
the edit retains all 24 parent identities and all 54 interface records.
Ten parents are identical. The resulting 48 Bézier spans are restrictions
of those 24 design volumes.

The [optional analysis replay](../../scripts/experiments/compact_floor/README.md)
uses this geometry without changing the saved parent net. It is scoped
to one public study. The operator itself has no fixture dispatch.

## Recovering the edge work

| Starting point | Reuse and boundary |
|---|---|
| 7b9e4f977, preserved separately in d35b749cc | Extract the frame from the source and compose homogeneous profiles before normalization. The historical ruled sweep sampled a fitted moving frame and did not close the bracket. Do not copy its planner or its empirical tolerance. |
| d47093492 and ad39960f3 | Three equal rounds on the old whole-cap construction produce a sphere tangent to three cylinders. The test three_fillet_vertex checks polynomial identities. A matching external corner may collapse one side at the cap. A blind floor also has a neighbor underneath. Collapsing its shared strip would change that interior interface. |
| 0b0550d95, ea5c36e97, 4a8b19990 and a980cd4c4 | Independent setbacks, unequal meridians with a bound on the larger round, editable three-rail history and a common homogeneous scale. Retain the stock operator. The incident floor rule reuses the physical setbacks. Distinct constant sizes on separate edges do not specify a varying section on one rail. |
| [Triangular fan](triangular-edge.md) | Build a treated section before extrusion. Preserve that compact alternative for longitudinal edges. It does not construct an interrupted spatial blend. |
| [S3](../results/s3-native-edge-feasibility.md) | One specific rational wall already has a nonrational offset. A free-form wall can require a certified approximation and a different partition. No general rolling-ball solver follows from rational source data. |

Historical rechecks on this stack used three_equal_fillets_meet_on_an_exact_sphere_tangent_to_three_cylinders,
three_at_once_then_resize_one_rail and adjacent_rounds_replay_spline_directions_in_the_same_gauge.

### Affine field on a physical contour

The library entry point round_floor_varying takes a sharp wide body, a
named closed floor, an unused operation identity and a FloorRadius.
Use a positive rational reference radius at a specified point and a
dimensionless in-plane gradient. At a wall point P the requested section
radius is r(P) = r0 + g · (P − origin). This is a field in model space.
It is independent of the speed of the curve and the ordering of its parents.
A zero gradient calls the original constant operator. The varying route
requires paired strips. It does not reinterpret any saved host feature.

With P=C/W, write r=R/W. Bound the field by the positive-weight control
hull on every span. Require a positive lower bound and an upper bound b
below the available height and circular radii. Use b only for the common
height knot and reference net. In an unchanged homogeneous scale the
section is affine in r. Compute two nets before storage and form
(W − R/b) H(0) + (R/b) H(b) in Bernstein arithmetic on each span.
Multiply all coordinates on the full transverse row, including its
weight. In particular, interpolating independently normalized nets or
multiplying nodal radii by nodal normals gives a different surface.
The contour degree can double while the number of parents stays fixed.

At each station the meridian equation above holds with that station's
radius. Both contact tangents are preserved. This specifies circular
normal sections, with no assertion of a variable-ball envelope or
higher-order continuity at a curvature break. Require the complete
oriented interface check and the strict Bernstein certificate. Reject
incompatible supports, exhausted curvature, nonpositive bounds, a
gradient along the height, nonrepresentable coefficients and failed
certificates atomically. No approximation allowance is consumed.

The public_swept_radius test projects back to the original spine and
checks the distance equation on both strips, transformations and
refusals. Seed 20261228 defines 50 additional cases in generated_swept_radius.
For an independent volume check integrate along the original outline.
The added area per unit length is (1 − π/4) r² − κ (5/6 − π/4) r³,
where κ is the inward curvature. This includes the area factor 1 − κd.
The slot uses (35,25,4), 1 and (1/40,0,0). The rounded recess uses
(40,25,4), 1 and (1/50,1/100,0). The resulting volumes were
37749.89659257 and 33392.64996077 mm³ in both the integral and OCCT.

After building the sharp input in the replay above, run

```sh
cargo run --locked --offline --profile iter --example compact_floor -- \
  --varying "$work/sharp.body.json" 'composite/feature-2,feature-3,feature-4/end' \
  finish 35 25 4 1 1/40 0 0 "$work/variable"
```

### Noncircular spline strips

The exact offset primitive in edge_ops::offset also serves as a frame
certificate on the wide body. The earlier curved band work e9c8b58fe
established the local construction. The floor operator now composes it
on the entire paired strip and checks every neighbor. No sampled circle
fit or matching by shape name is involved.

For a span (X,Y,W), take D = (X′W − XW′, Y′W − YW′). Require an exact
polynomial square root S of D · D, strictly positive by the shared
Bernstein certificate. Orient D in increasing parent parameter and let
the sign σ put the recess on the left. For r=R/W require a positive
Bernstein lower bound on

    S³ − σ R W det(D,D′).

This is the local curvature condition 1 − rκ > 0. Scale S and D together
to match endpoint weights on successive spans. Multiply every row of
the source parent in this direction by S. The new rail has weight WS.
At the floor the homogeneous shift is σ R (−Dy,Dx), at the wall the
height numerator is RS. Both use the same quarter-circle construction
and the same integer normalization as the other strips. Adjacent spans
must agree exactly on the normal and the height at their common endpoint.

The extra path accepts fully extracted spans above degree two on
otherwise admissible paired supports. It applies to constant and affine
radius fields. The normal denominator raises the contour degree, never
the parent count. Storage, positive weights, coefficient signs, knot
multiplicity, degree budget, interface orientation, closed profile and
the strict determinant check can all cause an atomic refusal. A
non-polynomial speed is a refusal on this path. The historical bounded
offset of an isolated curve does not certify a complete volume corner.

The test rational::public_free_form_rail modifies the two incident
parents of a sharp body using three cubic spans with derivatives
proportional to (−1+h², 2h) for linear h. It verifies exact rational
orthogonality, branch and circular section identities on both sides
of the interface, a transformed copy and a constant size. Perturbing
one handle preserves the shared input curve and removes its rational
unit field. Refuse before publication. Seed 20261228 specifies the
additional generated_free_form_rail test. In the named variable case,
the STEP reopens as one valid solid. Integrating the signed swept area
and the analytical strip density above gives 37629.62364687 mm³.
OCCT adaptive integration at 1e-12 gives 37629.62364687 mm³. Its
default fast volume estimate via FreeCAD gives 37630.9231 mm³.

**Limits.** The two support surfaces are a plane and an extruded wall.
The construction is exact for normal sections on a compatible source.
Matching traces are positional. At a curvature jump the term
(1 − κd) in the along-rail derivative can change while the radius
derivative stays nonzero. Tangency between neighboring fillet patches
then needs separate verification. No assertion of arbitrary surface
intersection, rolling-ball equivalence, global clearance for an
unverified input, or analysis accuracy follows. Keep the existing
whole-cap sphere operator available. On a blind pocket the coincident
limit r=ρ would also collapse the footprint at an interior radial
break. Refuse until a corresponding volume construction and its
singular set are certified.

## Shared stations for smooth radius changes

The separate `round_floor_eased` call samples the same field as
`round_floor_varying` at selected stations. Request it explicitly with
`--eased` in the compact_floor example. It does not redefine the affine
law in space. Preserve the source revision because the choice of rail
stations is part of the design. Additional design stations may change
the interpolated radii. Later analysis knot insertion preserves the map.

For each wall-to-floor interface use its exact common comparison partition,
including contact ends, and pull the stations back through the oriented
affine maps. Insert missing knots with full Bezier multiplicity in the
two participating parents. Subdividing each rail independently was
rejected by the interface check on the slot. Its two sides had different
span counts. No new parent or automatic interface is needed.

On each normalized span with positive endpoint radii A and B use cubic
Bernstein coefficients (A,A,B,B). The radii agree under reversal. The
first derivative vanishes at both ends. Multiply homogeneous nets by
the scalar law exactly, including the control weights. On a rational
moving frame multiply the radius by the old weight polynomial before
forming the shift. Preserve the existing reach and closed-span tests.

For the design face write X = C + d N + h Z. C is a regular G1 planar
rail parameterized by arc length, N the inward normal, Z the common
upright axis. At each station the along-rail derivatives of d and h
vanish. Both one-sided tangents of X are then positive multiples
of the common rail tangent, since 1 − κd is positive. The cross-section
tangent is shared and nonzero. This gives G1 on the treated boundary,
including a line meeting an arc. It does not impose derivative
continuity on the internal volume maps. A true sharp turn, a nonpositive
station, inadequate clearance, inconsistent contact, unsupported
normal or storage overflow refuses without changing the source.

The named public_eased_stations test uses exact endpoint, derivative
and quarter-point checks on a slot, a rounded rectangle and a noncircular
cubic chain in two frames. The generated test defines 50 further
instances with seed 20261228. The slot and cubic examples retained all
24 parents and 54 interfaces and gave a strict map certificate. The
optional native solver ran at orders seven and nine on each. There is
no independent stress qualification. No variable-radius host history is
inferred from a scalar SolidCraft operation.

## Certified normal length on spline walls

Use `round_floor_eased_bounded` or the explicit `--bounded-eased`
option. The input, paired contact partition and radius stations are
the same as in the eased route. Keep the exact square-speed branch
whenever it succeeds. Never invoke approximation automatically on a
constant host finish or inside the exact radius-law API.

For a regular planar rational rail (X,Y)/W let D be the numerator of
its derivative, A = D·D and S = sqrt(A). Given rational positive endpoint
speeds, construct the cubic Hermite interpolant to S and its derivatives
at the two ends of each normalized span. Add a multiple of t²(1−t)²
using one Newton length correction at the midpoint. The correction is
rounded relative to the smaller endpoint speed. Denote the resulting
polynomial by H. The endpoint jets are unchanged. Require all of

```text
H > 0
A > (1−ε)² H²
A < (1+ε)² H²
(1−ε) H A > sign · W · R · det(D,D')
```

by strictly positive Bernstein coefficients on the entire closed span.
R/W is the prescribed radius and sign sets the orientation. Choose
ε as the smaller of COLUMN_RELATIVE and APPROX divided by the maximum
radius. The last inequality ensures positive reach of both the exact and
bounded station maps. The multiplier S/H has value one and derivative
zero at the ends. Replacing the normal denominator S by H preserves the
normal direction and the station tangent planes. The resulting lateral
offset error is at most ε times the local radius, everywhere on the
meridian since its inset is between zero and that radius. The height is
unchanged. This bounds deviation from the defined normal-section sweep.
It does not bound distance to a rolling-ball envelope or to a different
host blend. Both affected boundary pieces carry the method, domain,
relative bound and conservative absolute bound in existing metadata.

Refuse uncertified inequalities, irrational or zero endpoint speeds,
other invalid frames and overflowing control storage. The existing
Bernstein determinant now accepts the full stored 128-bit coefficients
before arbitrary precision evaluation. No weakening of sign tests.
The native field accepts degrees through seven. This leaves an explicit
refusal above seven even when the CAD result is valid.

Run `cargo test --locked --offline --test compact_floor public_bounded_`.
The named cases use a perturbed cubic with nonsquare speed, a rational
quadratic chain, and transformed copies. Check perpendicularity to the
original tangent, the squared offset bound and exact station endpoint
lengths. The exact mode refuses these inputs. A stronger curvature
perturbation is a negative control. Seed 20261228 defines 50 generated
admissions. On the named cubic the recorded bound is 0.0000015 mm.
OCCT read one valid solid. Adaptive volume was 37629.75283812 mm³.
The order-nine pressure replay returned the same volume at that precision.
Those two measurements check the represented body. The deviation proof
above is independent of them.

## Oblique extrusion frames

The explicit native floor and radius-law operators also accept an
obliquely extruded parent complex if the height direction has an exact
rational unit vector. Use the first control pair only to propose the
frame. Reflect its height to the local vertical, reverse one lateral axis
to preserve orientation, transform all control lattices and the origin
and gradient of the radius law, and run the same geometric tests. Return
through the transpose, restore unmodified parents verbatim and repeat
the structural, oriented interface and vertex-span Jacobian checks.
There is no angular tolerance. A nonrational unit vector, overflow, shear
or failure of the original predicates rejects the operation. This does
not extend how the host resolves its own face IDs or admit new singular
sets for analysis.

The oblique regression compares every lattice up to a single homogeneous
scale against a separately rotated and scaled solution, including a
bounded variable law. A seeded generator covers 50 transformed inputs.
The named test includes a refusal. Run the generated test separately.

## Saved step on ordered returns

Use a sibling checkout of the personal FieldCraft fork at
`f76a8b848d6905206588b78d92716c2918aee596` linked to this kernel.
Build its fieldcraft-cli. With solidcraft-cli on PATH, run from
the kernel root with a fresh directory for each command.

```sh
tests=tests/regressions/closed_arc_columns
python3 "$tests/rolling_plugin.py" "$COMPONENT" "$PLUGIN_CHECK"
python3 "$tests/rolling_field.py" "$FIELDCRAFT_CLI" "$FIELD_CHECK"
```

Both scripts recreate the three ordered histories through the same
SolidCraft commands. The first runs the installed component harness
in an isolated directory. The second uses the stored step command in
FieldCraft. Its setup selects F1:-x and F1:+x by name, clamps the former
and applies 1 MPa on the latter, with isotropic aluminium, E = 70000 MPa
and Poisson ratio 0.33. It embeds the source, checks it byte for byte,
copies the study alone to a temporary directory, opens and solves it.
The check requires five native parents, a positive finite energy,
the named support, opposite resultants of 500 N and three finite field
samples. A successful replay tests command integration and force balance.
It gives no accuracy estimate for stresses. The commands do not update
any user installation or run the desktop UI.

On kernel 61e682656 the plugin suite passed all 93 checks including the
three histories. A development build of the command component without
LTO exceeded the 16 MiB host limit. Relinking with the WebAssembly
linker's --compress-relocations reduced it to 16308915 bytes and the
harness accepted it. The distribution build settings remain unchanged.

| Edits in order | Unknowns | Energy (N mm) |
| --- | ---: | ---: |
| R1 then R1 | 4500 | 0.35736736 |
| R2 then R1 | 5694 | 0.35705221 |
| R2 then unit chamfer | 5694 | 0.35677781 |

Each saved study used native_uniform with 30 mm target spacing.
These are smoke-test results on the named models only. They are
independent of the standalone corner-only pressure check.

## Connected terminal selections in the history adapter

A single terminal finish may use a floor split across several named
operations, a stock cap at the foot of an added wall, or a recess in a
part with other heights. First try ordinary history replay. For the
extended class require a signed cap, a named side and a witness on that
level. Join exposed caps only through a shared side interface reaching
both tops. All named cap seeds must lie in that same connected component.
A merged straight wall may continue along identical endpoint positions
and normals. Neither a turn nor a gap transfers identity. Check the
witness on the resulting chain. Reject an absent, repeated or ambiguous
selection, an inconsistent face sign or a different cap component.

Use the orientation of the exact tangent relative to the circle centre
to choose inward or outward offset. The inner offset needs radius
clearance. The outer offset at a boss grows away from its axis.
The selected walls share a top. Additional tops must clear the full
band above the treatment. Transfer physical heights, then normalize
knots separately in each chart. All other contact, interface and
regularity checks still apply. No tolerance or coordinate snapping
is introduced.

Run `cargo test --test compact_floor -- connected_caps` for the three
public histories, stale identities and 50 seeded translated, permuted
and scaled multi-height cases. The paired engine checks the three
volumes against integrated circular segments and the force balance
under pressure. These checks do not qualify local stress.

### Prior height stations and rotated cuts

An affine height spline may contain interior knots both below the
selected floor and in the surrounding wall. The column check proves
degree one in height, equal homogeneous section controls on the entire
ruling, and exact heights at its knots. Use the actual height extent
when indexing one planar row. For each new radial control with
homogeneous endpoints A and B, reinsert every original station t as
(1−t)A + tB. Retain all original height knots. The other strips of the
junction use the same exact interpolation. A nonprismatic ruling still
refuses this compact construction.

The regression `transforms_compact_faces_picks_and_geometry_in_the_same_frame`
uses 17 seeded stocks with each of the three right-handed principal-axis
permutations. It checks full body equality after undoing the permutation,
including region maps, interfaces and weights, with both profiles and
translated, rescaled stocks. The previous vertical-only selection lost
compact placement after rotation. One interior knot was sufficient to expose
the indexing defect. A reversed support name must refuse.
