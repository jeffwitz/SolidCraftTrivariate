# Embedded-edge preparation and parent-preserving treatments

Kind: Capability.
Status: native implementation integrated into `main` from
`codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02. Remaining
class and plugin limits are recorded below.
Implementation base: published `1139d70`.
Policy: [embedded sharp edges](../decisions/2026-12-01-embedded-sharp-edges.md)
and [native parents](native-nurbs-volumes.md).

## From the ribbon to the stored geometry

A caller submits one `EdgeTreatmentRequest` to `edge_ops::treat_edges`.
Its face lineage pair and piece index identify the selected design chain.
A caller can inspect `EdgeTreatmentOutcome::Refused` and its previous model,
or persist the audited model returned by `Accepted`.

| Current geometry | Constructor reached through the public entry | Replacement and verification |
|---|---|---|
| Prepared extrusion-parallel crease | `embedded_edge_edit` resolves the crease and calls `nurbs_fold_edit` on its reference parent. A qualified pocket-floor termination edits the coupled supports. | Rebuild the fold from its reference, compare protected interfaces and replay chronological edits. |
| Closed cap/through-wall rim of a rounded or layered native stock | `edge_ops::curved_parent_edit` resolves the collar sectors, constructs their certified offsets and modifies the aperture side of their control nets. | Keep parent identities and the opposite collar boundary. Verify offset error, interface maps, orientation, winding and separation. |
| Open cap/lateral chain on that operand | `edge_ops::exterior_parent_edit` edits the outer sector rows and their terminal contacts. Its adjacent-bevel branch intersects both half-spaces. | Keep the aperture-side rows. Check the boundary of the removed strip, opposed interfaces and overlap on replay. |

SolidCraft can authenticate a stored operand once with `AuthenticatedEdgeSession`, compare its projected STEP boundary with the displayed body, then apply the same request to that immutable state. Selection, construction and output projection share the verified native transaction. A different operand requires fresh authentication.

The initial migration of a curved lip from an audited block-complex operand
and subsequent edits to its NURBS parents use the same lip constructor.
The compatibility block-complex path remains available to its admitted
operands. The host adapter has no geometry-construction role in any of
these routes. Orientation is one component of the proof. Global material
coverage also requires the boundary and separation checks specific to each
construction.

## Straight stock edge on apertured stock

The host resolves an open cap/lateral chain by its two face lineages. Piece
zero requires a single connected chain with two ends and all control points
on one supporting line. Exporting the chain as several coedges preserves
that selection. Closed opening rims keep their separate cap/through-wall
identities.

For a straight orthogonal stock edge spanning two perpendicular planar end
walls, the kernel can edit the outer side of a radially ruled layer that
bounds the opening, including a sharp opening before the first rim edit. The outer rows of the selected
sectors carry the circular fillet or the equal-setback chamfer. The adjacent
end sectors receive their shared contact columns. The opening-side rows
keep their geometry. The edit retains the parent identities, updates design
lineage, and participates in replacement and native history replay.

Admission requires a compatible axial span, a rational orthonormal frame,
clearance from the rest of the boundary, positive interior orientation and
matching interfaces. A setback reaching the adjoining layer is refused.
At one end, an existing symmetric chamfer on a perpendicular stock edge
may meet a second symmetric chamfer with a different setback. The axial
frame comes from the source layer and is checked against the current
parent controls. Exact knot insertion at the second contact height lets
the shared end column follow both half-spaces. The volume report deducts
their overlap and replacement recomputes later edits affected by the change.
Mixed fillet/chamfer junctions and treatment of the intersection line itself
remain separate classes.

## Native fillets and symmetric chamfers on a spline opening in rounded stock

A complete, uniquely identified cap/through-wall crease may bound a closed
spline opening. A pick on a verified piece of the same connected rim selects
that rim. The cap lineage distinguishes the upper and lower openings.

For an orthogonal wall surrounded by a single radially ruled collar with a
quadratic axial span, or an affine axial span adjoining an internal layer
interface along a curved rim, the kernel edits the aperture-side rows of its original
parents. Each contact follows the certified planar offset in the original
curve parameter. A span with variable positive weights uses its source denominator for the certified contact. When one contact span cannot meet the tolerance, the constructor inserts the internal contact knots into the same parent and joins the restricted curves after matching their homogeneous gauges. Below the axial layer height, a shared axial knot separates the retained
wall from the treatment. Fillets use a rational quarter-round. Symmetric
chamfers use a straight meridian joining the wall and cap contacts, with
equal physical setbacks. At equality the treatment occupies the entire
axial span and its wall contact lies on the preserved base. Each affected parent keeps its identity. The opposite
radial face and the base retain their exact maps. All remaining parents must
lie outside the collar slab.

Admission requires matching parent interfaces, positive interior Jacobians,
oriented planar strips and a simple closed aperture at every common section
height. A winding certificate and separation from every protected exterior
face bound the annulus. With the unchanged outer boundary and opposing
internal interfaces the resulting shell has degree one in the remaining
material. Declared boundary singularities are admitted for CAD. The source
and its preceding native history are retained for deterministic replay.

The regression uses a picked upper rim of a closed cubic spline on stock
with an existing exterior fillet. Multiple openings in the edited layer and
contact offsets requiring additional circumferential spans are outside this
implementation. Either contact of a native opening treatment selects its original rim for
replacement. A sharp rim on the opposite cap remains selectable when its
cap/wall lineage identifies a single closed ring. The native transaction
can add the second treatment on disjoint collar parents. It preserves the
first edited layer, including its controls and weights. Replacement replays
the active records from the original source, with one record per rim. Radii exceeding the axial layer height
require a cross-layer construction.

## Ordered gates

1. N1: authoritative NURBS volume, exact rational knots, evaluation,
   insertion, degree elevation and extraction. Full T3 qualification uses at
   least 50 generated cases, transformations and atomic storage/invalid-input
   refusals; routine T0–T2 checks use a small diverse subset.
2. N2: compare oriented partial parent sides by temporary common refinement.
   Inserting a knot in one parent leaves its neighbor byte-identical.
3. Census: count sharp design-edge sector valences using semantic lineage,
   including internal sectors that do not appear in the boundary shell.
4. Preparation: certify per-cell folded templates and their unchanged
   interfaces before choosing edge-driven groups. All material and source
   boundary lineage are preserved.
5. Fusion: recover exact tensor parents from oriented source cells, with
   each selected crease carried by an interior knot on one parent side.
6. Editing: contact computation, degree-two elevation, exact knot insertion,
   outer-row edit, positive span certificates, exact interfaces and coverage.
   Parent identities/count are invariant; only selected folded parents change.
7. Persistence/replay/STEP: canonical parents are authoritative. Replayed
   histories reject modifications. STEP is an independently checked boundary
   view, never the canonical volume representation.

## Initial geometric contract

The input is an audited native complex with explicit design-face lineage.
First admit constant-weight planar translation prisms and complete straight
extrusion-edge chains whose templates form a conforming tensor assembly.
Admission uses control-net identities and incidence, not source schema names.
The initial metric profiles reuse `construct_local_edge_profile` and its
rational-direction refusals. Additional families need their own predicates
and coverage proofs.

Preparation proves that a source cell is an exact bilinear planar translation
prism by a complete rational tensor identity, including degree-elevated or
nonminimal homogeneous representations of that same map. It does not infer a
prism from four sampled corners. Unrelated curved source parents are retained
unchanged. A curved outline with no sharp extrusion edge is an identity
preparation, not evidence that curved-edge treatment is supported.

The T1 and T2 templates handle isolated corners and the four-corner section.
An ordered material fan is rebuilt as two folded cells and residual quads when
its exact determinant and ray predicates admit the collar. The final choice
of free internal junctions uses ordered dyadic parameters on fixed internal
segments. It changes no material boundary. Strict bilinear determinants,
oriented boundary cancellation and a simple degree-one source boundary prove
coverage and nonoverlap. The original source is required to be a valid material
complex; neither local positive Jacobians nor structural incidence alone is a
universal global-validity certificate.

A folded parent has one curve direction, a linear interior-to-exterior
direction and an axial direction. The design crease is an interior C0 knot
of its exterior side. Contact values must be strictly inside its allocated
fold. Unaffected interface maps must remain exactly identical, including
their parameterization. The matching neighbor may have unrelated knot
partitions.

Fillets are exact rational conics tangent at both contacts. Chamfers are
degree-two representations of the exact contact chord. The edited physical
volume is checked against an independent section-area times axial-length
oracle. Regularity is certified on every closed extracted span; the singular
set is empty for this capability. No analysis-space claim is made.

The metric edit requires rational orthonormal directions and positive axial
translations. Exact contacts must lie inside the allocated outer rails, and
the contact triangle must stay separated from the four unchanged section
segments. Positive rational weights and monotone straight tails are checked
before certification. A material-adding concave edit also needs strict
separation of its swept contact triangle from every other current parent.
This conservative hull test may refuse a geometrically possible edit; it
cannot silently accept an unresolved intersection.

The contact knot values are derived from the exact profile and fold geometry.
For a chamfer, set `f1` and `f2` to the exact fractions of the two outer rail
lengths from the crease to their requested contacts. Use them as the starting
span widths. In the projected section each inner contact must lie strictly
on the material side of the directed chord. When a width reaches the half-plane
boundary, take half the distance to that boundary in parameter space. Clip
the chord split to the open interval visible from both inner rails, choosing
the interval midpoint if the natural split is outside. Scale the widths down
together to realize that split with constant global chord speed. For a fillet, choose
the neighboring span widths from the exact one-sided rational derivatives so
the outer tails and conic meet with the same global parameter derivative.
Contact knots retain multiplicity two. The inner side and two radial end maps
remain exactly unchanged; certificates and exact interface comparisons guard
the changed outer parameterization. Replacing a treatment may therefore
insert different exact contact knot values while retaining the parent
identity, degree, shape and multiplicity structure. Recompute starts from the
immutable prepared parent and replay reconstructs those values from the
request. Axial cap maps change with the requested material change. An internal
cap therefore requires a matching edited neighbor or a certified termination;
an unmatched cap is refused as `InteractionWithFeature`. The circular profile
is effectively C1 at both contacts: complete homogeneous derivative identities
are tested on both sides, including all interior-to-exterior and axial control
rows.

Variant B retains the old crease because its inner trace requires it.
Variant A removes it only after exact whole-parent knot removal. Mere
collinearity of three inner points is insufficient: their parameter speeds
must also match. Arithmetic exhaustion during removal refuses the operation;
it must not choose A or B according to storage accident.

## Refusals and invariants

Refuse malformed parents/lineage, nonembedded selections, unsupported fans,
nonpositive size, contacts outside the fold, irrational exact metric frames,
arithmetic exhaustion, unsupported overlapping edits, and unproved negative
or indeterminate geometry. A refusal returns the unchanged canonical model.
Source geometric validity is never inferred merely from a matching history.

Within the admitted parameter domain, repeated edits and replacement of a
chamfer by a fillet retain all parent IDs. Design boundary regions and edge
lineage record the change. Every persisted geometry record contains its
authoritative knots and controls, not an extracted-cell replacement.

Storage remains bounded: persistent homogeneous controls use i64 and rational
parameters use i128 pairs. Calculations and comparisons use arbitrary-precision
rationals before encoding. The temporary STEP compatibility view restricts
each source span independently and chooses its own positive homogeneous
gauge; it does not first encode an unnecessarily refined complete parent.
A genuine final-cell storage overflow is still an atomic refusal.

## Public construction, persistence and export

`embedded_edge_edit::prepare_operand` is the migration/construction boundary:
it audits the source, prepares all admitted sharp extrusion edges, fuses their
folds and stores one authoritative `native_nurbs_body_v1` body. The
`embedded_edges` example also accepts a source recipe directly, so temporary
Bezier construction cells need never become the user's editable result.

Further requests go through the existing `edge_ops::treat_edges` API. Semantic
selection uses the original design-face pair and piece index. These identities
remain available after a treatment, allowing replacement of that treatment.
An edit starts from that edge's prepared source parent, keeps other edited
parents intact and reports the incremental volume change from the previous
state. Chamfers and fillets share degree two and the contact multiplicity
structure. Replacement may adapt the stored basis. Each affected parent must
match a direct construction of the requested operation from the same reference,
including its controls, knots and lattice size. This bounds storage independently
of the number of replacements. Protected interface maps are compared exactly
on common refinement. The `knot_closure_size` report counts inserted knot
values, including multiplicity, relative to the previous accepted body on
propagated parents. The affected-parent list includes the selected fold
parents and all propagated parents.

The `embedded_nurbs_operand_v1` envelope holds the immutable source snapshot,
the dimensionless preparation policy, operation records and current native
body. Audit reconstructs the source and every accepted operation and compares
the complete body, including knots, controls, topology and lineage. Altered
controls, altered knots and removed history are rejected. No intermediate
edited-cell list is persisted in the history.

`export_operand_step` replays the operand before export. The current STEP
adapter makes a bounded conforming temporary view for the existing boundary
exporter. This view may contain more cells than the persistent body has spans;
it never replaces or refines the persistent parents. A direct multispan
surface exporter is a separate optimization. The native-body structure,
local regularity and construction-specific material proof are distinct from
this compatibility adapter's budget.

The previous persisted-Bezier request path remains available for legacy
operands. It is not extended by this capability. Top/bottom edges, arbitrary
curved chains, three-edge vertex blends and SolidCraft UI replacement retain
their separate gates. The owner-approved Q12 W/F/R disposition enables only
the specific pocket-floor termination class described below; it does not
qualify other vertex or termination templates.

## Pocket-floor termination work (narrow public class)

At the worktree base `c95d74d14050c5906b950b5f3009fde872c738b8`, editing a
blind-pocket fold parent alone changed its floor trace and correctly refused
with `InteractionWithFeature`. The isolated branch now couples the matching
lower support and floor parents for the narrow class below.

The owner approved Q12 on 2026-12-02 for the W/F/R disposition on a straight
orthogonal concave edge terminating at a planar pocket floor. The isolated
branch now enables one narrow public native class: a rectangular blind pocket
with one simple polygonal horizontal cap, one planar floor lineage, one unique
pair of support parents and a straight orthogonal concave selected edge. The
operator transfers exact traces through the fold/support/floor interfaces,
checks all affected interfaces and orientation, and proves lower material
coverage by the admitted cap-boundary and local 3-ball checks. The first public
fillet test passes with unchanged parent IDs/count, exact visible floor
co-edge, an independent volume oracle, deterministic operand replay, positive knot propagation to the lower
parents, and a declared
order-one singular boundary stratum including its extracted Bezier span
domain.

For adaptive contacts, each transfer uses the union of the exact source
and target knot breaks restricted to their interface rectangles. The
interface orientation supplies the tangent permutation and reversals. The
affine map of each tangent interval sends the breaks into the destination
parameter domain. On each side, interior breaks are fully refined to that
tangent's degree for exact Bezier terminal-row transfer. Source refinement is
temporary. Target refinement persists in the same NURBS parent and propagates
through the support-to-floor interface where its contact is strictly internal
to the partial trace. Whole-parent IDs, interface regions and the geometric
acceptance checks are preserved. An incompatible degree, exact encoding
failure or incompatible homogeneous gauge still refuses the transaction.

The combined review regression mapped the edited fold span `[0,191/192]`
to `[1/192,1]` on a reversed support tangent. The support already carried
`1/2` and had inserted `1/192`, so it contained two spans where the fold trace
still contained one. Restricting the fold trace at the mapped prepared break
completes the common partition without modifying the persistent fold basis.

The narrow rectangular witness accepts a symmetric chamfer and two
different fillet radii through the public operation. The chamfer places
previously absent oriented contact knots in both persistent lower stages
at full tangent degree. The second fillet replaces the first and reproduces
the same parents as a direct fillet at that radius. The tests verify exact
operand replay, stable parent IDs and unaffected parent controls, a fixed
lower cap and independent signed material-volume bounds from the stored
prismatic profiles. An oversized replacement refuses atomically. The trace
transfer unit test covers 64 seeded exact basis pairs over all eight
orientations in both traversal directions, with rigidly transformed and
uniformly rescaled maps.

The 12-pocket T3 workflow labels every composed floor request
`exploration_only`, records accepted outcomes separately from refusals by
typed code, and does not count those requests as supported successes. Its
summary reports zero required-support cases because the isolated rectangular
witness is a separate mandatory test. Holes, multiple or curved cap
boundaries, other termination/junction classes, disjoint concurrent edits and
plugin integration remain open. The synthetic W/F/R witnesses are separate
construction oracles. The public tests invoke the native transaction.

The W+F+R exploration now has both a synthetic chamfer witness and a synthetic
circular fillet witness, each retaining the same four persistent parent IDs.
For the fillet, extracted Bezier spans remain temporary: exact interface
comparisons, positive spatial certificates, fixed external traces, exact
adjacent-rail checks with Bernstein cones, vertex-fan checks, and pairwise
separation establish the lower partition. The exterior boundary is proved
to be one fixed simple rectangle. An
independent analytic oracle reads the stored upper-parent controls, proves the
modified boundary is the full quarter circle (polynomial circle identity plus
Bernstein monotonicity), and uses a rational Machin interval for pi to bound
the resulting volume change `(1-pi/4) r^2 h` below `10^-18 mm^3`. This is a
synthetic local witness, not a closed-pocket operator. It does not activate
`treat_edges` or the SolidCraft plugin. Details and one-command reproduction
are in
[`termination-l6a.md`](../cad/embedded-edge-operations/termination-l6a.md).

For this task, routine validation uses the repository's current tiers:
`make check-dev` (T0), `make check-fast` (T1), `make check-integration` (T2,
also the `make check` compatibility alias), and `make check-full` (T3).
Only focused checks pertinent to the current exploratory milestone are run;
the large generated qualification is reserved for its explicit milestone.
Per-request geometric certificates, exact interface comparisons, material
coverage and atomic refusals remain mandatory and are not relaxed by the
shorter development loop. See [`docs/validation.md`](../validation.md).

## Qualification log

The corpus sizes and transaction counts below are completed T3 qualification
evidence, not a per-commit requirement. For routine development, see the
representative checks in [`docs/validation.md`](../validation.md); retain the
full campaign for future capability milestones and explicit requalification.

The focused native-parent suite passes 8 volume tests (including 60 generated
parents), 8 interface tests (including 50 generated interfaces and all eight
orientations), and 9 temporary-view tests. Five folded-parent tests include
200 exact local edits, degree/multiplicity-compatible replacement and complete
contact-derivative identities. The complete preparation campaign passes all 50 generated plate
sources and all 30 named sources. Coordinated templates across existing axial
layers also pass 50 generated pocket columns; they preserve source layer
levels and floor parents and do not invent selected edges below a pocket.
The earlier 18/30 named inventory and its 12 refusals remain archived.

Public-operation tests pass 50 generated plate workflows, with three distinct
edge edits and replacement of the first chamfer: 200 accepted transactions,
unchanged parent identities and unaffected parents, independent actual-map
volumes, and exact final replay. The named plate's five STEP states pass three
independent rereads each. The native and STEP numerical volume checks are
distinct from the native construction certificates.

See the [integration report](../cad/embedded-edge-operations/validation.md)
for exact counts, sizes, commands, full-gate status and remaining limits.
Census and capability diagnostics do not claim universal corpus coverage,
optimal initial parent count or an IGA performance improvement.


## Complete rectangular cap perimeter

A public `OuterCapEdges` request identifies the cap and its four distinct
lateral design faces. On sharp stock the constructor requires one orthogonal
affine cap parent, rational unit directions, and a complete exterior region
on each of the four walls. Neighbours may meet the support at the protected
back face. Its wall widths must exceed twice the requested size and its
depth must exceed the setback. A fillet uses one constant radius. A chamfer
uses equal setbacks.

The parent retains its identity and gains an axial knot at the contact
height. Its transverse sections are rectangles inset by the wall profile.
Adjacent treated walls share the same parametric edge at each corner.
Extraction produces temporary cells for the orientation certificate and
exchange. For a fillet, the height map has a simple boundary zero on the
selected cap. Section widths, the axial ordering and orientation certify
coverage. Analysis admissibility is deferred.

SolidCraft resolves the four selected coedges, or the boundary of the selected
cap face, to that explicit perimeter request. The historical general
`Face` request retains its existing block-format replay semantics. The two
records are distinguished by their persisted semantic selection.

An edit on the opposite cap can reuse the same parent if there is positive
wall height between the two bands. Exact common-basis refinement and
homogeneous gauge matching preserve the first band. A replacement rebuilds
from the sharp source and reapplies the other active band. For opposite
bands that overlap or exhaust the central wall, the previous state is
returned with a size refusal.

The history stores the sharp source, the request, and the native body.
Replay reconstructs the parent and compares it exactly. A later through-cut
uses a temporary conforming view of this parent. Existing saved block-based
perimeters retain their replay path.

Run `cargo test --release --locked --offline --test native_cap_perimeter`.
The oracle integrates the stored parent maps and checks each mitre against
its requested profile. The seeded suite varies stock dimensions, placement,
scale, cap and operation. It exercises oversized requests as atomic typed
refusals on the named cases. This contract covers one rectangular loop.


A complete native cap treatment also admits a single `Edge` on the opposite
cap when its two semantic faces identify one exterior lateral wall and that
cap. Each transverse section moves only the selected side. The three other
wall supports remain planes. The width normal to the selected wall must
exceed the setback and the two axial contact bands must be disjoint.
The entire inherited band retains its map. Its parent also carries the
new circular or linear profile, including the two intersections with
the end planes. The removed volume is edge length times the profile area,
with no mitre correction. The single-edge treatment can be replaced
through either contact. A different edge on the same cap is an atomic
`InteractionWithFeature` refusal. Replaying a subsequent through-cut
reconstructs both active cap records before projecting the stock.
