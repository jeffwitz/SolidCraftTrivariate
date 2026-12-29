# Closed profile removal on a native lateral face

Native-only development contract. A failed cut stays refused with the
original body intact. Host Boolean substitutes, including separate demo
files, scripts and launchers, are forbidden. Only the evaluated native
volume can supply a display boundary.

The native extrusion command accepts a single closed contour made of the
section planner's positive-weight NURBS spans. Coordinates and depth use
millimetres in the attached sketch frame. The support is identified by its
original extrusion face lineage. A finite cut introduces a pocket floor.
A through cut on the admitted section introduces its wall and an opening on
the opposite face.

## Admitted geometry

* Rectangular extrusion stock, with sides parallel to the sketch frame axes.
  A sketch on any of its four sides may contain a general closed profile
  accepted by the existing exact section planner. The scope includes rotated
  and translated rectangular sections when the face frame follows the stock.
* The same stock with an earlier orthogonal circular blind pocket and native
  treatments on that pocket, provided there is a separating plane and the two
  native constructions certify. In the first construction the separator is
  parallel to both extrusion axes. The complete control hull of the new
  profile must be on one side and every prior pocket, floor and treatment
  surface on the other. The new pocket may be blind or through.
* A finite four-sided rectangular cut also admits a separating plane parallel
  to its entrance behind the new floor. Its backing face is tiled with exact
  rectangles. This allows its lateral projection to overlap the old circle.

The two slabs partition the rectangular stock exactly. The new profile slab
comes from the existing section builder, or the Cartesian box interpreter for
the rectangular backing case. The latter builds occupancy on ordered plane
indices. Each index is mapped to its exact physical coordinate. Native
incidence checks certify the reconstructed subface maps, their orientations
and full parameter coverage. The original pocket requests and subsequent
treatments are replayed in their original world frame, including their own
geometric validity and regularity certificates.

This operation repartitions the stock. Identifiers of design faces on the
original stock are inherited. A curve-source interval is transported only
when its parameter correspondence is certified. Internal interfaces remain
NURBS subfaces. The operator adds no geometric tolerance of its own.
Numerical analysis admissibility is a separate qualification.

Unsupported operand histories, non-rectangular stock, conflicting face
identity, insufficient clearance and unmatched interface charts refuse
the transaction. A missing separator is inconclusive about physical
intersection. In particular a finite non-rectangular cut facing the old
pocket can be disjoint even though its current backing chart cannot be
sewn to a rectangular subface of the old stock.

Run the kernel cases with
`cargo test --profile iter --locked --offline --test transverse_profile_cut`.

## Perforations created in the original extrusion

An untreated, axis-aligned rectangular section may already include closed
subtractive NURBS loops. These are part of the section recipe. They have
no preceding blind-pocket edit. For a finite lateral cut, project the
positive-weight control hulls onto the inward face normal. Require a plane
strictly between the requested floor and every projected removal.
If the original hull overlaps the floor, temporarily bisect the ambiguous
Bézier spans with exact de Casteljau subdivision (at most 12 levels).
Positive weights bound the signed distance from below on every child.
The minimum certified child bound replaces the coarse control bound.
Contact, a point beyond the plane, or an exhausted proof budget refuses
this construction. No subdivision is written to the source sketch. This is
a sufficient clearance test. A refusal does not establish intersection.

The rear section is replayed with its entry wall moved to that plane and
all original loops unchanged. The front band accepts an aligned rectangle
or a closed polynomial profile of three Bézier spans when the following
chart certifies. Use the lowest sketch vertex, order the contour
counterclockwise and split the outgoing span at half and the opposite
span at quarters (one quarter and three quarters). The six resulting
arcs bound two Coons floor patches. Straight spokes connect the contour
to the outer grid. Loft to the Cartesian grid at the separator and
extrude the surrounding patches to the entry face. All joins require
exact oriented trace agreement and complete coverage, including partial
interfaces. The rectangular scaffold is never published as the spline.

The input quantization contract is unchanged. Every warped cell must
pass exact map classification. The grid is a candidate and can fail,
including after re-quantization changes an almost tangent corner.
The operation repartitions the stock and may change parent identifiers.
No arbitrary spline intersection, edge-treatment replay, or general
mechanical accuracy claim is included.

Run `cargo test --release --test perforated_section -- --include-ignored`
for history replay, rollback, a rectangular tool and 50 seeded changes
of depth, position, axis and scale on the quantized spline regression.

## Exterior cap after a lateral profile cut

A first exterior perimeter fillet or chamfer following a separated
lateral profile on an untreated rectangular through-perforated section
can use a clear band at either end. The attached sketch's vertical axis
must point along positive stock Z. This path is independent of the
circular blind-pocket crossing constructor.

The profile control hull must leave strictly more material than the
vertical setback. Choose a horizontal seam beyond that setback and
strictly before the hull. Rebuild the lateral profile below or above
the seam, without moving the sketch. In the clear band the front is a
straight extrusion. Insert its interface breakpoints before fitting
the perimeter so the two sides interpolate the same edge displacement.
The original through contours continue across the seam on matching
restricted maps. Front faces reconnect by exact affine subface overlap.
Check coverage, orientation and trace equality before publishing.

The cap operator retains its usual regularity and approximation rules.
The partition and parent identities can change. Interior rim treatments,
multiple lateral edits and general spline intersections are outside
this extension. An unsupported or unproved edit leaves the previous
revision intact. The generated test in `perforated_section` exercises
50 translated, rotated, rescaled and resized fillet and chamfer cases.

## Crossing mixed NURBS sweeps

The through hole in a rectangular extrusion and the lateral cut both use
the same quantized, clamped NURBS span contract. The input parser extracts
homogeneous Bézier spans of degrees 1 through 5. We retain the source degree,
weight ratios and sketch entity for each span. There is no rectangle, line,
circle or spline dispatch in the synchronized intersection. The fitted graphs
are cubic regardless of the input degree. No edit to the source sketches,
history format or host permissions is needed.

Each loop must bound two ordered graphs over the shared coordinate X.
For projected homogeneous controls (P, Q, W), positive weights are required.
Isolate turns from P'W − PW' in Bernstein form. A monotone span with
constant P/W is an end wall, with extent given by Q/W. It may close either
end in place of a point. Interior jumps, several competing end walls,
unresolved events, folds and coincident floor spans refuse transactionally.
At a wall, subtract exact oriented subface joins from each incident affine
face in its parameter domain. Only the exposed tiles belong to the wall.
Their labels retain the source entity. These rectangular partial joins
terminate cuts without splitting neighboring persistent volumes.

Let t be the monotone cubic parameter proposal and G one fitted coordinate.
For degree p and homogeneous numerator H, check both signs of

    (APPROX / 2) W(t) ± (H(t) − G W(t)) ≥ 0

coefficientwise in degree 3p+3, or degree 3p for constant unit weights.
This certifies each complete assigned source interval. Parameter inversion
only proposes controls. The bound concerns each quantized source profile,
including the old hole. It does not bound motion of a near-tangent
intersection point. Interfaces of the reconstructed material are exact.

For a full-depth lateral opening with distinct projection ends, the
two interval complements give the complete remaining cross-section.
Take their Cartesian product without constructing a zero-thickness backing.
Refuse a depth outside the stock in the native attachment contract. The
[placed timeline](operation-dispatch.md) first clips the axial extent of
a through cylinder to the stock. Blind treatment bands have their own
narrower domain. Use the exact orthogonal partition for identical projected extents of through bores with intersecting perpendicular axes.

For a blind opening the floor F can pass completely behind the
first hole, or cross the far wall A(X) while remaining behind the near wall.
The latter case adds roots of Q − FW to the common projected events and
pins each corresponding fitted endpoint to F within the same certificate.
The front and rear material are classified from the ordered Bernstein
controls. Where the floor ends inside the void the back material extends
to A. Varying side traces can travel as internal knots within one backing
parent to avoid incompatible interval propagation through the conforming view.

When a material gap A − F tapers to zero, orient the shared parameter s
from the tip. Use s = u + v − uv and r = v(1 − u/2) on the unit square.
The map covers 0 ≤ r ≤ s ≤ 1 and has determinant 1 − (u+v)/2. The depth
F + r (A(s) − F)/s is polynomial because the constant term of the gap
vanishes. Both height graphs use the same s. The opposite chord is split
into two exact halves and no face is collapsed. Certify the resulting
trivariate map independently. Geometric acceptance and analysis admission
remain separate. No general near-wall crossing or arbitrary loop arrangement
is claimed. Opening treatments retain their own narrower contract.

Run `cargo test --profile iter --test perforated_section mixed_nurbs -- --include-ignored`
and `python3 tests/references/crossed_sweep_volume.py`. The latter clips
the original bore by the side opening and depth via Green's theorem. The
volume check on the 24 and 26 mm examples is a regression diagnostic with a
0.5 mm³ allowance. The profile certificate above is the acceptance test.

For the earlier complete cubic crossing, the front material is the Cartesian product of the remaining
height and depth intervals. The positive derivative of the abscissa and the
ordered Bernstein coefficients give positive interior determinants. The rear
wall includes the cut footprint. At its tips use Coons maps with a bisected
opposite chord and certify their Jacobians separately. A simple boundary and
positive interior orientation give one covering of each tip. Affine partial
interfaces terminate splits on adjacent full faces. Approximation subdivisions
are knots inside parents. The partition changes and parent IDs may change.
Mechanical admission remains separate.

Run the perforated_section integration test and its ignored
seeded_synchronized_sweeps case (50 variations). The independent reference
in tests/references/crossed_sweep_volume.py integrates both original areas
by Green's formula and the product of their chord widths over the common
projection. The volume regression allows 1 cubic millimetre on that fixture.
The geometric acceptance criterion is the separate whole-interval bound above.

## Selection across fitting knots

**Crossing evidence (23 December 2026).** Partial interfaces and a
polynomial multispan direction are not sufficient: both also occur in
ordinary capped sections after knot insertion. Require two complete
incident parent faces with `pocket_wall` lineage, nonempty operation and
sketch entity identities, and distinct operations. One face is a local
section end (axis 2), the other a lateral wall. These are tensor axes,
not world directions. Missing evidence, including only lateral walls,
keeps the ordinary split-edge path with one face per wall region in
region order. Planar caps still merge by feature. This is a conservative
presentation gate, not evidence that any particular pair may merge:
the existing ownership and exact seam checks below still apply. The
geometry, regularity classification, tolerances and solver gates do not
change. Exercise `ordinary_wall_regions_survive_fifty_refinements_and_similarities`
in `section_patches` and `seeded_synchronized_sweeps` (ignored, explicit)
in `perforated_section` for both sides of the distinction.

Plugin 0.6.14 rebuilds the display from the unchanged parent nets. This
path requires partial interfaces, polynomial multispan geometry and no
embedded fold. It groups connected coplanar portions by ownership and
joins polynomial ruled strips only with the same source entity, metadata,
orientation, degree, piecewise Bezier layout and an identical full end
trace. The same geometry is written with internal knots. A removable
edge vertex has two incident visible edges with the same two faces and
unchanged tensor side on each curved face. Straight chains must also
pass exact monotone collinearity. Keep branches, unmatched sides,
non-polynomial curves and changes of design identity separate.
No distance threshold, snapping or material operation is involved.

The 50 generated crossings check that export preserves all native data,
each edge occurs twice with opposite senses and no isolated degree-two
fitting vertex survives on those fixtures. The 40 mm receipt retains
the original native revision and 76 edges. SolidCraft still reports
flat surface corners and curvature and speed warnings. This check covers
selection topology only. Reopen older displays with their matching package
or regenerate from the original sketch for this new presentation.

## End treatment above a crossing

For a synchronized blind sweep with a rectangular exterior, the native
perimeter operator can work on a clear upper or lower band. All terminal
columns must be linear in height with constant footprint and sufficient
control-hull clearance for the requested axial setback. The crossing and
the hole remain in place. Shortening a column remaps its partial side
intervals at fixed physical heights. The terminal span can occupy any axis of a unit-domain
parent, in either direction. A full control layer must coincide with the
end plane. The adjacent row must have identical homogeneous X, Y and W
and lie strictly inside the stock height. Earlier spans need not have
the same footprint. The new upright band copies the terminal trace with
both degrees, knots and weights. The second tangent reverses if required
by the parity of the axis permutation and the sign of the height map.

An interval endpoint strictly inside the shortened knot span keeps its
physical height. For adjacent knot a, and old and
new cap heights H and H', its new parameter is
`a + (t - a) (H - Z(a)) / (H' - Z(a))`. The ratio must agree along
the side and the result must be strictly inside the span. Endpoints on
earlier knots stay fixed. Only side incidences reaching the end plane
contribute depth breaks. These propagate along matched linear depth
directions in the band, respecting trace orientation. This supports
a projection tip next to ordinary sweep columns and the backing with
internal height knots behind a blind floor. The existing cap constructor
certifies its treatment before exact trace and orientation checks on the
assembled body.

For an edge command the host operand check and face picker consume a
single presentation of the verified revision. The application still
compares STEP DATA, resolves the two incident faces by lineage and writes
the changed body from the native feature. Nothing carries over to another
revision. The shell builder validates domains once per parent, skips
repeated knot values during transport, and rejects vertices outside the
exact coordinate bounds of a straight segment before testing collinearity.

No extra fit or tolerance is introduced. Insufficient clearance, unsupported
column layout or failed certification abort the edit. The seeded T3
perforated_section test exercises 50 moved, scaled and rotated cuts. The
desktop regression compares removed volume against integration of the inset
rectangle and checks replay and oversized-radius refusal. This qualifies
construction only. For oversized rim presentations, equal Cartesian
coordinates share a display record, retaining separate topology and weights.

Run `cargo test --profile iter --test perforated_section mixed_cap_oriented_columns`
for the 30 mm crossing regression and
`cargo test --profile iter --test perforated_section seeded_mixed_cap_columns -- --ignored`
for 50 translated, rotated or scaled selections. Check sign and removed
volume against the straight-edge cross-section (a triangle or a square
minus a quarter disk), map classification, exact interface orientation,
atomic clearance refusal and representative replay. This concerns the
outer end edges. It does not extend the rolling-ball construction to
an intersection curve inside the void.

SolidCraft 0.63 CLI reception (0.6.22) used separate copies of the
30 mm cut with a through spline and a rectangular lateral sketch. The
previous package refused the upper front edge with
`crossing_cap_requires_vertical_columns`. After correcting the geometry,
the first WASM candidate exhausted its 30 s limit. A diagnostic run with
extra headroom confirmed that the edit could finish. After sharing the
presentation and reducing repeated exact work, the **standard package**
completed all three commands under the original 30 s and 100 billion
instruction limits. The following are individual host observations.

| Selection | Operation | Guest time | Fuel (billions) | Final volume (mm³) |
| --- | --- | ---: | ---: | ---: |
| Upper front edge | Fillet 0.25 mm | 14.94 s | 40.79 | 70325.086853 |
| Lower back edge | Chamfer 0.25 mm | 12.51 s | 33.84 | 70323.918504 |
| Upper perimeter | Fillet 2 mm | 21.51 s | 52.76 | 70131.599540 |

Each result has one closed shell and 73 native parents. The original
volume is 70325.965379 mm³. For the entire perimeter the integral of the
rectangular inset gives 70131.599540 mm³. To check a saved document use
`python3 scripts/check_native_feature_document.py DOCUMENT.sc --companion DIR --kernel target/release/solidcraft-trivariate`.
The matching companion revisions are required.

SolidCraft 0.63 CLI reception (0.6.15): select the four upper outer
edges after the 40 mm cut, Fillet 2 mm. The default 30 s and 100 billion
fuel settings were insufficient. The isolated package used
`scripts/package_solidcraft_plugin.py STAGE OUTPUT --guest-ms 90000 --fuel 220000000000`
with `--plugin-limits` pointing to
`{"max_deadline_ms":90000,"max_fuel":220000000000}` for this profile only.
Observed guest usage was 57,617 ms and 128,321,399,483 fuel. The successful
timeline edit retained 28 unchanged parents. The display payload before
embedding the reference was 778,334 bytes. Leave the default package limits
unchanged. This remains a slow edit, not an interactive preview guarantee.

Reopening the saved edit in SolidCraft showed one closed shell and
166928.995652 mm³. The native document audit recovered the transverse cut
and cap treatment. SMLib still flagged 51 checks on its derived import,
including flat corners, knot discontinuity and low curve speed. Four edge
gaps reached at most 7.443e-7 mm. A closed display shell does not establish
host editability. Do not repair or replace the native operand via host solids.

## Rational wall presentation

On fitted partial-interface bodies, the derived display can join adjacent
strips of one design wall along the first parameter. Require identical
lineage, metadata, winding and degrees, a reversed common coedge chain,
piecewise Bézier longitudinal spans and a common transverse basis (one
span up to affine scaling, or identical knot vectors). Compare every
homogeneous seam control after one global rescaling per strip. Keep the
original strips if gauges disagree, the net exceeds storage or the surface
has contact rails. No tolerance, change of native maps or analysis claim.
The unit test varies gauges and poses over 50 cases and rejects equal
Cartesian seam controls with incompatible relative weights.

On the crossed 2 mm cap, unguarded merging of contact charts failed SMLib
mass properties (1022). Keeping those charts separate reduced the upper
aperture wall from 35 display faces to five, with the original closed
volume in SolidCraft. Previously cached presentations may require replay
with the matching plugin. Never reinterpret old face indices as new picks.

## Transverse opening diagnosis

For an actual host edge, resolve the two current face ordinals in either
order. Require a pocket wall of a transverse operation and its exact
recorded lateral entry identity. A cap, another hole, or a stale ordinal
does not identify that pair. This is a semantic diagnostic only, without
a geometric tolerance or change of regularity. It does not authorize an
edit or assert a complete selection. The generated crossing sweep checks
the resolver on 50 poses. See the [opening blocker](../blockers/2026-12-14-transverse-opening.md).

## Opposite end after a crossed perimeter treatment

A transverse profile crossing a through section followed by an exterior
cap treatment can receive another exterior treatment at the opposite end
of the same stock. Require clear linear terminal columns there and the same
nonseparable stock classification used by the first band. Isolate that end
on the current body, allocating distinct band parent identities. Never
rebuild from the unedited section to obtain room. Keep the opposite
treatment unchanged. The end-band tolerance, map certificates and refusal
rules still apply. In particular a treatment reaching the opening is
refused atomically. No mechanical admission is implied. The seeded
perforated_section sweep exercises 50 transformed histories, including
both end orders. See the [edge audit](../reviews/crossed-edge-selection/README.md).

Run `cargo test --profile iter --test perforated_section varied_opposite_edges -- --ignored`
for 50 additional histories. These vary a transverse cubic handle, stock height,
depth, exterior entity names, translation, scale and orientation. They exercise
each rectangular side individually, alternating fillets and chamfers across
opposite ends. Check the first band's parents for exact equality, the final
incidences and the removed volume against the swept cross-sectional area.
This test starts with an admissible through section. A separate attempt to shear
its vertical aperture failed during initial planning (`section_patches_no_ring_plan`),
before any treatment. It is outside this test's coverage.

### Shared graph slopes at artificial breaks

New local transverse cuts use the tangent-v4 replay context. Within a
single monotone source branch, at an interior event imposed by the other sweep’s projection extremum,
evaluate the original derivative at the shared inverse parameter. Use
the same rounded slope m on both sides, setting the adjacent ordinate
to y + m Δx. Thus nonzero one-sided handles share an exact tangent line
even when their lengths differ substantially. This is geometric tangency
of the reconstructed graph, not equality of parameter speeds. Ordinary subdivision knots, true turns
and original branch ends keep their previous construction. Zero projected
derivatives at artificial breaks require refinement. Every candidate still
passes the full degree-nine position enclosure or is subdivided or refused.
The slope is a proposal, not a certificate of offset accuracy. Old local
contexts keep the original interpolation on read and deterministic replay.

The varied_opposite_edges test checks rational tangent collinearity under
changes of profile, frame, scale and entity identity. The named crossing
also exercises the through-hole turn inside the lateral spline. See the
[remaining opening obstruction](../blockers/2026-12-14-transverse-opening.md).

## Whole lateral opening on a synchronized sweep

Use the local tangent-aware crossing context (plugin 0.6.19). Pick a
rim edge at the entry wall, enable **Treat the entire contour** and
select a fillet or chamfer. The resolver requires the original entry
wall and transverse sketch identities and checks the picked edge against
the entry plane. The history uses the existing cap descriptor, with the
outward end in the sketch frame. Legacy cuts must be explicitly rebuilt.
A selection never migrates an older construction implicitly.

Admitted inputs are synchronized through and blind polynomial cubic
sweeps with a rectangular exterior, upright entry frame and sufficient
straight material before the through cut. A complete stock perimeter
treatment may precede the opening. The synchronized sweep is repartitioned
and that treatment is replayed. This changes supports and can change parent
identifiers. The stock and sketches are unchanged. Separable, partial,
mixed or deeper edit histories outside this path are not qualified here.

1. Split off a constant-depth front slab, twice the axial treatment
   depth or twice the largest preceding perimeter setback if greater.
   Reject any intersection with the through cut's depth control hull.
2. In the entry frame, insert the T boundaries as knots on the front
   support. Retain the interfaces to the core and any previous treatment
   as protected ports. Both half walls and the facing strip must use
   identical traces, including the vertical localization function.
3. At a projection turn, linear decay of lateral displacement from the
   rim into the material can reverse a narrow sector. For displacement
   d along the common sweep coordinate, the quadratic control row from
   the fixed side to the tip is (0, 3d/2, d). Its derivative at the tip
   points back along the sweep. The first interior control on the outgoing
   half wall takes 5d/4 to open the sector. These are candidate controls.
   A negative or inconclusive Jacobian still rejects the transaction.
4. At a projected handle no longer than QUANTUM, constrain the adjacent
   normal control before checking the existing Bernstein offset bound.
   The sweep and offset each retain their separate APPROX checks. There
   is no combined one-micron claim relative to the original ideal tools.
5. Check native treatment certificates, reconnect the slab and verify
   the full structure and orientations. This does not certify mechanics.

Reproduce with `cargo test --profile iter --test perforated_section turn_ -- --ignored`
and `cargo test --profile iter --test perforated_section seeded_opening_handles -- --ignored`.
The oracle integrates the original cubic speed and the parallel-area
increment L d + π d² over the treatment depth. The alternate profile
keeps a failed 0.25 mm offset as a rollback test. No automatic reduction
of the requested size is allowed.

## Balanced projection turns and exact local speed gauges

The opt-in `NativeFeature::set_balanced_transverse_profile` uses the same
two-graph cubic admission rules as a local transverse cut. A turn is a
projection extremum. Moving that event freely would break monotonicity.
The free variables here are the speeds on either side of the event and
the fitting points along each participating arc. On an interval of
length L with one turning endpoint choose its handle
δ = min(APPROX, L/3) and the other handle 2L/3 − δ. Their sum cancels the
cubic term of the shared coordinate exactly. The derivative is linear
between strictly positive endpoint values. If the fitting budget is exhausted, retry that strip with APPROX divided by 4, 16 and 64, then use the original handles. With two turns use δ at
both ends. With no turns retain the linear coordinate.

This changes the certified fit, potentially its knots and the number
of cells. The complete degree-nine enclosure against the input sketches
remains mandatory, including after subdivision. APPROX is a proposal
scale here, never a substitute for that enclosure. The guarantee applies
to each source profile, not to the location of their intersection or
the computed stresses. Topology, regularity and analysis checks remain
separate. Existing contexts retain their previous replay rules. A new
validation context records the balanced policy for a new revision.
Keep the source document and use a matching reader for the new copy.

```sh
cargo build --profile iter --example gauge_probe --example solve_polynomial_native
target/iter/examples/gauge_probe feature.json balanced.json
python3 scripts/solve_native.py --model balanced.json --job job.json --engine rust \
  --field certified-polynomial-q2-c0 --desktop --rust-polynomial target/iter/examples/solve_polynomial_native \
  --output balanced-study
cargo test --profile iter --test perforated_section seeded_balanced_turns -- --ignored
```

The example requires a transverse first edit, replays the following edits
and refuses an unchanged body, inconsistent replay or an existing destination.
Resolve supports and loads from design identities again after rebuilding.

For a separate exact local experiment, run
`python3 scripts/experiments/sweep_gauge.py STUDY CELL AXIS --point U V W`.
On a full unit Bézier span multiply homogeneous control line i by
aᶦ bᵖ⁻ⁱ for positive integers a,b. The resulting map evaluates the
original at at/(b(1−t)+at). This moves interior samples on the same
curve, fixing both ends and their tangent directions. The diagnostic
compares the same endpoint, away from singular rails. It does not update
the atlas. Applying this on a shared tangent would require transporting
the parameter change to every matching trace. A speed change alone
cannot separate parallel directions. Run the independent identity test
with `python3 -m unittest discover -s tests -p test_sweep_gauge.py`.
