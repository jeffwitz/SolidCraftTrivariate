# Native trivariate chamfers and fillets

**Status:** historical capability and reusable offset primitives. New native
body edits follow the persistent-parent contract in
[embedded-edge-treatments.md](embedded-edge-treatments.md), integrated into
`main` from `codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02.
The legacy Bezier-partition operators remain for compatibility; do not extend
their persistent cut-propagation strategy for new native NURBS work.
**Plan:** [edge-treatments-plan.md](../cad/edge-treatments-plan.md)
**Project status:** [../STATUS.md](../STATUS.md)

**Architecture priority (2026-12-01):** the owner requires persistent NURBS
parents and forbids automatic logical-volume splitting for knot refinement.
The [embedded-edge contract](embedded-edge-treatments.md) now defines the
first parent-preserving treatment gate and construction-time templates.
The [D6 decision](../decisions/2026-12-01-native-nurbs-parents.md) and
[migration contract](native-nurbs-volumes.md) govern further construction work.
The closed curved-collar implementation below is an experimental geometric
checkpoint; it is not the completed canonical-parent architecture.

## Desktop compatibility dispatch

An authenticated import with a nonempty design-face table consisting
entirely of block, side and feature triples uses the legacy selected-edit
resolver. This path requires the audited model and matching STEP DATA,
supports legacy face and edge groups, and uses the existing size grid and
tangent-chain rules. It never retries a refused history or a failed
lineage-based edit. Persistent parents and sketch lineage retain their
dedicated resolvers. No additional geometry class or regularity guarantee
is introduced.

## Successive straight cap chamfers on an existing partition

For a single straight rim segment with symmetric setbacks, the local cap
constructor can move the common rail of two adjacent rectangular cells when
the requested contact crosses their interface. Both cells must span the
edge, share an entire cap-parallel face and expose the same wall lineage.
The setback must lie strictly inside the combined depth and cap width.
Rational frame lengths give exact contacts on the quantized input.

The constructor preserves the cell inventory. In the plane normal to the
edge, the new section is the original section clipped by the specified
chamfer chord. A straight shared segment divides it into two convex
quadrilaterals, extruded along the edge. The native audit checks incidence
and both stored volume maps. Outside the admitted support the original
typed refusal applies. History replays both operations in order.

## Rational-normal offset foundation

The [NURBS treatment plan](../cad/edge-treatments-nurbs-plan.md) retains
integer homogeneous storage and uses arbitrary-precision rational arithmetic
for the new offset identities. `edge_ops::offset::offset_planar_bezier`
constructs a planar offset when the hodograph squared norm is an exact
polynomial square with a certified positive normal length. It preserves the
input parameter interval and returns positive integer homogeneous controls,
an exact zero deviation bound, or a typed layer-level refusal.

This is an algebraic primitive, not solid admission. Offset approximation and
local curvature diagnostics are available as separate primitives below. The
closed-collar construction described below supplies an additional, restricted
solid-admission proof. Other junctions and general spatial blends remain open.
Volume construction is geometry-first under D4 and may use declared collapsed
parameter boundaries when the physical solid remains valid.
A mathematically exact offset can still be singular or self-intersecting;
the primitive must not be used to approve a CAD edit before those gates exist.

## Offset-band feature clearance

`edge_ops::offset_clearance::certify_band_clearance` proves separation of a
ruled band between two corresponding positive-weight rational curve spans
from an obstacle curve. Exact control-hull boxes and dyadic subdivision cover
the entire band, including its interior. The caller supplies the clearance
margin, including construction envelopes if needed. A certificate records its
method, margin, nodes and depth. Budget exhaustion returns
`InteractionWithFeature` with unresolved parameter intervals; it is not a
claim of collision. Invalid nets or margins return `OffsetNotCertifiable`.

This operator is conservative and separate from offset generation. Apply it
to every applicable source/offset/obstacle span pair. It does not establish
self-injectivity, winding or the validity of the original loop arrangement.
No solid may be admitted from this certificate alone.

## Native straight cap-edge construction (current qualification)

`edge_ops::treat_edges` now applies one audited class-C edit through the
frozen request API and stores it in `solidcraft_operand` history as
`engine: "treat_edges_v1"`. The geometry-only constructor is also the history
replay implementation, so accepting an edit requires exact equality between
the stored candidate and a replay from the original native model. A refusal
returns the untouched input model.

The qualified class-C path supports an open straight cap-to-wall edge across
conforming degree-(1,1,1) translation-prism spans with constant positive
homogeneous weights, perpendicular transverse directions, a symmetric chamfer
or circular fillet, and geometric regularity mode. The terminal sectors must
form convex prism fans identified by exact incidence; external terminations
must be perpendicular to the selected edge. The original single-block class-V
extrusion-parallel path remains available on true translation prisms. Pythagorean
axis lengths are handled exactly. For irrational transverse lengths, contact
parameters are rounded to the smallest dyadic denominator that bounds each
contact coordinate error by `APPROX/4`; the positive-weight control-hull
argument bounds the resulting surface deviation by `APPROX`. Shared traces
are constructed once and copied. The constructor transports the initial
parameter cuts through exact interfaces, completes the terminal-fan cuts,
and replaces the selected corner children with rational polar tiles.
Central tiles preserve their original oblique end planes;
terminal wedges complete the treatment up to the physical stock ends. Fan
preparation is also transported through exact cap interfaces into supporting
layers, preserving the interfaces needed for a second nonadjacent treatment.
Inherited face lineage is transferred through the cut and triangle maps; only
constructively identified treatment faces receive new provenance. It re-audits
exact incidence, closed-shell connectivity and geometric orientation. The
reported signed volume is an outward rational interval that includes
edge-length and cross-section-scale enclosure error, as well as the fillet
section's rational pi interval.

The existing SolidCraft edge-treatment route already calls this public API
and publishes the accepted native operand through one timeline edit. This
release-path coupling is being qualified separately; it does not broaden the
kernel constructor's admitted class.

For this straight-edge path, requests in `RegularityMode::Analysis`, multiple
selected chains, closed or segmented physical edges, non-orthogonal frames, asymmetric chamfers and
classes F/T/X return typed refusals. Additional longitudinal subdivisions,
incompatible sector cuts, non-prismatic terminal neighborhoods, and unproved
geometric candidates also remain refusals. The requested size must fit the
local source cells: a physically feasible blend can exceed this partition's
qualified local setback. This is necessary but not sufficient: each exactly
reduced homogeneous net must also fit the existing integer storage. A size
inside the geometric bound can return atomic `ArithmeticOverflow`; admission
is not monotone with decreasing size. This patch does not add traversal across
whole cells for larger treatments. Face selection that expands to multiple
edges is currently refused as an unsupported junction. The non-Pythagorean
path is qualified through the kernel API and replay audit; SolidCraft desktop
qualification so far covers the exact axis-aligned witness only. There is no
claim of generic coverage for the refused cases.

The terminal-wedge certificate is recomputed from stored controls, including
exact radial descendants produced by a later operation. It proves interior
injection, positive orientation, and the declared optional polar face and
contact-edge singularity. It does not promote the strict closed-domain
certificate or analysis admissibility. Contact edits are planned on immutable
source nets, then encoded with one exact homogeneous gauge per affected
block, preserving relative weights and common traces without a global gauge.

The perforated-plate regression now accepts both a 0.25 mm fillet and chamfer,
and a second 0.05 mm fillet on the opposite edge of the same accepted body.
Stored-map volumes, replay, tamper rejection, and independent STEP geometry
are checked. See the [J1 correction and validation report](../cad/edge-multiblock-j1-validation.md).
The generated multiblock acceptance corpus contains 50 varied shapes with
proper monomial rotations, translations and uniform scales. Arbitrary-direction
multiblock qualification remains open; the existing single-block irrational
frame tests do not establish that larger scope.
The method used to build its curved source already has a canonical geometric
audit and is now admitted to the existing STEP/affine consumers; changed
source controls still fail canonical replay.

The night campaign's circular-bore blocker is resolved by the separate closed
curved-collar path below. The historical failure and original missing steps
remain recorded in
[`2026-12-01-circular-cap-rim.md`](../blockers/2026-12-01-circular-cap-rim.md).

The night campaign also exercises the remaining refusal paths through the
public API: a blind-pocket floor/wall edge (class F), a face selection that
expands to multiple cap edges, and cross-entity tangent-chain expansion all
return typed refusals with the original operand unchanged. These checks make
the current admission boundary explicit; they do not qualify those classes
for treatment.

## Closed NURBS cap-edge construction

Work kind: **Capability**; experimental checkpoint, further extension paused.
The implementation branch
`codex/nurbs-curved-edge-treatments` starts at current `main`,
`300e68466ef76283363688890370446d31a38464`. Qualification is recorded in the
[implementation plan](../plans/2026-12-01-curved-nurbs-edges.md) and the final
validation record. The source of admission is the audited block complex,
not its recipe family or an entity name.

### Admitted geometric predicates

The public `treat_edges` transaction accepts one selected, closed class-C
cap-to-wall chain with complete semantic lineage. Its supporting cells must
form a complete cyclic extrusion collar: a planar rational source curve, an
original back curve, and a constant orthogonal extrusion. The detector proves
these properties from the stored controls and exact face incidence. It
identifies the parameter axes and their orientation, so an axis permutation
or a rational spatial rigid motion does not select a different algorithm.
The axial unit vector must belong to the rational coefficient field.

The radius or symmetric chamfer setback must be positive and fit inside the
first axial layer and the certified collar. The constructor uses the existing
exact rational-normal offset when available; a certified approximate offset
must pass the same subsequent storage, join, incidence and geometric gates.
No curve is classified as a circle from sampled points, and no source curve is
replaced by a polygon. Each actual stored net must fit the existing `i64`
homogeneous storage after exact common-gauge reduction. Supported tensor
degrees permit one curve direction up to degree 12, with the other directions
at most cubic and at least one linear direction.

### Construction and physical validity

A physical offset generally is not an isoparametric cut of the original
collar. The construction therefore splits each complete supporting column
into a source-to-offset normal strip and an offset-to-original-back residual.
Axial depth cuts and required curve subdivisions are propagated through the
original complex. At the chosen cap, the normal strip is replaced by an exact
rational meridional triangle or quarter-disc template. The complete candidate
remains a union of trivariate rational Bézier volumes.

Every replacement is checked against the orientation of the original chart.
Automatically reversing an invalid residual would otherwise conceal an offset
outside the collar. The reconstructed collar must preserve its original outer
and inner boundary maps, close every longitudinal seam, and have consistently
positive planar Jacobians throughout the strip interiors. Its oriented degree
then equals that of the valid original collar. Positive local degree and the
unchanged boundary rule out missing or overlapping material; a closed shell
and sampled positive Jacobians alone would not establish this conclusion.
The retained meridional template lies inside that certified normal strip.

The stored-map certificate is recomputed from the actual control net. It
checks the ruled/normal-template identities and exact Bernstein positivity of
the normal-chart determinant at both radial endpoints. Polar boundary
collapses and an original back trace collapsing to a point are explicit
singular sets. Exact radial descendants of an already certified polar tile
are recognized by reconstructing and comparing the complete rational map.
Strict closed-domain positivity remains a separate diagnostic, and analysis
qualification remains deferred.

Exact common traces are compared as rational maps at the same parameters.
Removing a separable common homogeneous polynomial factor is permitted; equal
physical loci with different parameterizations are not treated as interfaces.
Every exterior face must have exactly one constructive source owner or a new
treatment owner. Acceptance additionally requires exact native-history replay.

The volume-change report encloses the integral of the actual rational normal
chart, using exact Bernstein integral bounds, the meridional area and first
moment, and rational bounds for pi. Independent tests integrate the serialized
trivariate maps and compare them to analytic references; sampled quadrature
is an oracle, not the production geometric certificate.

### Explicit limits and required qualification

Open curved-chain terminations, arbitrary spatial NURBS edges, asymmetric
chamfers, unresolved offset joins, incomplete collars, unproved material
coverage, exhausted degree/subdivision budgets and primitive integer overflow
remain atomic typed refusals. An exact offset alone does not admit a solid.
Multiple selected chains and cross-entity tangent-chain expansion retain their
existing junction refusals. This capability does not qualify the singular
parameter maps for IGA or claim a general rolling-ball blend operator.

The T3 qualification suite requires the named circular-bore witness on both
caps with both operations, at least 50 seeded transformed/scaled admitted
instances, a genuinely noncircular rational-normal source with an independent
area/perimeter oracle, exact source lineage, independent stored-map volumes,
STEP export, exact replay, tamper rejection and byte-identical refusals. This
is a milestone qualification, not a per-edit or per-commit gate. T0–T2 use a
small diverse deterministic subset and never claim full capability coverage.
Final results and any remaining limitations belong in the validation record;
a primitive test alone does not satisfy this public-operation qualification.

## Phase-2 preflight and construction coverage

`edge_ops::request::classify_model` classifies creases of a structurally audited
complex with complete operation/entity lineage. Its sufficient geometric
predicate proves an orthogonal tensor extrusion along each block's w direction
by coefficient identities. It recognizes V, C and F by actual sweep geometry
and source roles; other creases are X. This does not prove injectivity, offset
clearance, junction validity or constructibility.

Semantic face names are canonical JSON triples `[operation_id, role, entity]`.
Only one connected chain per face pair currently has a qualified piece index
(0); disconnected pairs are refused rather than ordered geometrically.
Cross-entity tangent-chain expansion and vertex selections remain explicit
junction refusals. These names are a kernel preflight contract, not a qualified
SolidCraft sidecar mapping. Missing lineage yields `LineageUnavailable`.

`edge_ops::classify_request` resolves a face or edge request to this inventory.
`edge_ops::treat_edges` checks the resolved spans against the admitted witness
above and returns an atomic outcome. The span resolver checks shell incidence
and stored traces before returning a target. The separate `offset_failure`
function maps layer refusals to frozen public codes while retaining the cause.
The prior constructor blocker remains historical context for the cases that
are still refused.

## Goal

Provide native chamfer and fillet operations on audited trivariate bodies and
make the same operations available through SolidCraft. “Generic” means that
production admission is based only on predicates computed from the operand:
edge and curve class, frame, local size, junction, closure and certificates.
No recipe name, fixture dimension, coordinate, radius, center or block ID may
select a production construction.

The native kernel owns native geometry. The plugin resolves a user selection,
calls the kernel and publishes the complete result in one timeline edit. A
native refusal preserves the operand. Host geometry construction is prohibited.

## Frozen API

The public Rust types live in `src/edge_ops/`:

- `EdgeTreatmentRequest`: audited operand, persistent selection, operation,
  regularity/reporting mode and optional approximation override. The active
  CAD constructor uses geometry-first D4 admission; an analysis flag is
  reserved for later qualification and must not change geometric acceptance.
- `EdgeTreatmentOutcome`: complete `Accepted { model, report }` or typed
  `Refused { code, details, previous_model }` result.
- `ConstructionReport`: one record per resolved crease chain, including
  class, curve type, exactness or deviation bound, method, regularity,
  singular sets, certificates, affected blocks, knot-closure size and signed
  volume change.
- `RefusalCode`: the stable set listed in the plan. Additions require the
  campaign coordinator.

Selections use persistent design-face pairs and a piece index for an edge,
one design-face identity for face selection, or a design-vertex identity.
Tangent-chain expansion is explicit or uses the documented resolver default.
All lengths and tolerance bounds are exact rational millimeters at the API
boundary.

## Approximation policy

For certified approximations, `APPROX` defaults to 1 µm (0.001 mm). A request
may provide an explicit override. Without that field, the bound must not
exceed 10 µm (0.01 mm). A fit or a sampled distance is not a certificate.
Every approximate result records the proof method, parameter domain and
per-span bound. If the bound cannot be proved, refuse with
`OffsetNotCertifiable`.

## Regularity policy

CAD construction is geometry-first. A zero Jacobian or a collapsed parameter
boundary is not by itself a geometric rejection. Declared singularities may
include control rows, rails, edges, vertices or complete parameter faces; they
are not restricted to contact rails. A strict positive-Jacobian certificate
on the entire closed parameter domain is not an admission requirement.

Every accepted result must instead establish the physical geometry: certified
target deviation, exact shared traces, closed shell, complete material
coverage, no fold/reversal in the material interior, no self-intersection and
no volumetric overlap. Use exact construction identities or a suitable
injectivity and coverage proof. Failure or indeterminacy of a strict
positive-Jacobian test alone is not sufficient to refuse; unresolved
geometric validity still is. Sampling is diagnostic only.

Record the singular locus and the geometric argument used. Mark analysis
qualification `deferred` or `unresolved`; field-space constraints, singular
quadrature and regular-map reconstruction do not gate CAD construction in the
current work. This does not claim that every singular map is suitable for
simulation.

## Collapsed parameter-boundary constructions

The collapsed-corner path may represent a parameter face by a curve or a point
while retaining an ordinary rational tensor-product control net. Collapse
must be proved as an identity of the rational map, not inferred from one row of
controls: projective equality along each row is insufficient when relative
row weights still depend on the allegedly collapsed parameter. Require an
exact common-factor/separable-weight proof or another exact polynomial
identity showing that the Euclidean image is independent of that parameter.
Positive weights are required on the noncollapsed material map.

For a point-image face, incidence records its canonical homogeneous point and
omits the parameter face from the two-dimensional shell. The local certificate
divides the homogeneous Jacobian numerator by the forced second-order boundary
factor and certifies the remaining sign away from the face. A higher-order zero
or another unresolved boundary singularity is reported as indeterminate; it
is not called a physical geometry failure. The certified square-cone witness
additionally has an exact inverse away from its apex. This witness does not
imply global injectivity for arbitrary point-collapsed maps.

For the prepared two-span corner, also prove the intended simple convex
ordering and nonzero signed areas of both radial sectors. For a polar tile,
the radial-section argument must be combined with a longitudinal injectivity
argument; if none is available, keep the first admitted witness to a straight
translational sweep. These are geometric validity checks, not IGA
regularity conditions. Coincident collapsed images do not form ordinary
two-dimensional interfaces, but their neighboring shell incidences must
still close without zero-length design edges or unowned material.

## Edge classes and construction order

| Class | Data predicate | Initial strategy |
|---|---|---|
| T | Crease is a tensor boundary curve of incident blocks; the two face tangents define its frame | Edge-span construction with exact trace propagation |
| V | Extrusion-parallel crease; both incident faces are lateral sweeps | Edit section and re-plan, or use the edge-span path |
| C | Crease lies between a cap and a lateral face | Edge-span construction over a generalized axial treatment span |
| F | Crease lies between a pocket floor and wall | Edge-span construction over the floor treatment span |
| X | Interior crossing, non-manifold edge or unsupported partial-face case | Typed refusal until separately qualified |

The revised NURBS plan supersedes the original line/arc construction split:
all constructions consume an offset and its bound. Exactness is the outcome
of a polynomial identity, not curve-type recognition. Vertex junctions remain
a later qualification stage.

## Two-edge corner junctions

The night campaign does not yet construct a two-edge cap mitre. The explicit
vertex request is refused with `JunctionUnsupported`. The new multiblock
straight-edge path qualifies a second **nonadjacent** operation. It does not
qualify adjacent treated creases or a vertex mitre; those requests remain
subject to the existing junction refusals. The test-only z-sliced
mitre witness is an oracle, not a production construction: its parameter
traces do not satisfy the campaign's N1 production contract. See
`docs/blockers/2026-12-01-two-edge-mitre.md`.

## Supported outcomes and refusals

For every requested crease of every admitted body and size, return either a
complete audited treated body or a typed refusal. The operator must not panic,
publish a partial edit, weaken a certificate or leave a modified state after
refusal.

Initial junction order is tangent-chain continuation; two treated creases at
a vertex with the third untreated when a miter is exact or certifiable; then
three equal-radius treated creases at an orthogonal convex corner when a
spherical patch is certifiable. Other fans return
`JunctionUnsupported { kind }`.

The refusal codes are `OperandNotNative`, `HostIdentificationFailed`,
`UnsupportedEdgeClass`, `OffsetNotCertifiable`, `SizeExceedsLocalLimit`,
`InteractionWithFeature`, `JunctionUnsupported`, `ClosureBudgetExceeded`,
`SectionPlannerRefused`, `CertificateNegative`,
`CertificateIndeterminate`, `ArithmeticOverflow` and
`AnalysisModeUnavailable` and `LineageUnavailable`.

## Invariants

- No model recognition in production.
- Invariance under translation, axis permutation, 90-degree rotation and
  uniform rescaling within the input contract.
- Exact results commute with those transforms exactly; approximate results
  remain within `APPROX`.
- Preserve logical design-volume identities wherever the construction allows;
  spans and knots are not automatically new design solids.
- Preserve exact shared traces and complete shell closure.
- Refusals preserve the previous model byte-for-byte.
- Report coverage by edge class, source curve type, junction type, operation,
  size class and refusal code. Do not describe unsupported cases as generic.

## Persistence and SolidCraft behavior

Persist native operands in a sidecar in the document companion directory,
keyed by host feature identity and content hash. New STEP output carries only
the sidecar key and hash. Continue reading documents whose operands are stored
in STEP comments. The plugin must show whether a body is native, native-tool
plus host-Boolean, or host-only. Refusal details include the code and failed
measurement. Undo and redo restore exact prior and next states; save/reopen
restores the native operand and operation history.

Before selecting an alternative identity mechanism, verify whether SolidCraft
preserves STEP face labels on import and exposes them through `model.edges`
and `model.faces`. Geometry may verify a persistent identity within the
host-reported tessellation tolerance; geometry alone must not invent one.

## Qualification

Use the frozen campaign in [the implementation plan](../cad/edge-treatments-plan.md).
The acceptance thresholds apply per declared class, not only to a pooled
total. Independent checks cover closure, exact traces, certificates, analytic
volume where available, STEP/OCCT agreement where available, Hausdorff
deviation, face provenance, atomicity and invariance. Sampling is diagnostic
only and never an admission predicate.

## Certified approximate offset primitive

`edge_ops::offset_approx::approximate_planar_bezier` accepts planar rational
Bezier controls with positive weights and returns degree-one rational spans
on a tiling of the original parameter domain. Bernstein enclosures bound the
second derivative of the ideal offset. Linear interpolation error is bounded
by `M * dt^2 / 8`; outward square-root enclosures and endpoint quantization
are added before acceptance. The reported bound is rounded upward and checked
against the requested tolerance. Each shared endpoint is computed once and
copied. Stored positions use the existing 1 nm grid.

This initial primitive caps the requested error at 1 micrometre and has bounded
subdivision. It does not yet implement the full request override policy.
Its spans are C0, not a qualified tangent-preserving offset spline. A small
positional error alone is insufficient for a volumetric treatment. Refusals
are typed but the approximation refusal payload does not yet contain the
failed interval and best achieved bound required by the complete campaign.
`request::approximation_failure` maps these causes into the frozen API.

## Exact local fillet profile primitive

`local_edge_span_profile::construct_local_edge_profile` constructs an exact
rational circular conic for a convex corner when both supplied integer rail
vectors normalize to rational unit vectors. For the interior angle
`theta in (0, pi)`, the contact setback is
`r * (1 + cos(theta)) / abs(sin(theta))`; the conic uses positive weights
proportional to `[1, 1, 2 / (1 - cos(theta))]`. The rail order is canonicalized
by semantic name and stable geometric tie-breaks so reversed selections yield
the same control net. The extent check uses the computed setback.

This is only a 2D profile primitive. It does not sweep or insert a volume into
the block complex, and `edge_ops::treat_edges` still returns
`SectionPlannerRefused` after successful preflight. Integer directions whose
norm is irrational remain explicitly refused; no certified approximate
direction path is claimed here. Concave corners, vertex junctions and
whole-solid certificates are not covered by this primitive.

## Local curvature diagnostics

`edge_ops::offset_validity::certify_local_offset_validity` bounds the signed
factor `1 - d*kappa` using exact rational Bernstein ranges and outward square
root bounds. Results distinguish regular, reversed, exactly singular, source
degenerate and unresolved intervals. The equality case is reported; it is not
admitted as a solid. Every report explicitly says global validity is not
assessed. Band-clearance checks above complement this local diagnostic but do
not prove absence of self-intersections or winding changes.

## Source lineage currently carried

`face_profile_extrusion::build_with_lineage` carries supplied operation and
entity IDs through convex rational profile-tool construction and audit replay.
One entity may own several Bezier spans. It does not invent IDs for old models.
Stock add/cut with this API is refused until parent lineage can be propagated.
Unsupported profiles do not silently enter a provenance-free fallback.

The `sketch_layers_v2` NURBS assembly option now preserves each polygonal
source cell's boundary lineage and orientation. This is assembly of polygonal
cells, **not rational sketch-entity input**. Original NURBS knot intervals,
layered curved pockets, and the full `partition_nurbs_aware` provenance route
remain unqualified. These changes do not enable a new SolidCraft operation.

## Native NURBS input (bounded curve adapter)

`exact::nurbs::extract_clamped_bezier` accepts a degree, an integer knot vector
and homogeneous planar `(xw, yw, w)` controls. It performs exact BigRational
knot insertion; it does not tessellate the source. Degrees 1–16, at most 1,024
input controls and 4,096 refined controls are admitted. Curves must be clamped
with positive weights. A common homogeneous gauge is used for all extracted
spans, with explicit overflow refusal at integer storage.

`edge_ops::offset_nurbs::offset_planar_nurbs` accepts these NURBS data and an
explicit source ID. Output reports retain each original nonzero knot interval
and source-span ordinal. Exact offsets retain their rational curved geometry;
non-exact offsets currently use the certified rational-linear approximation
primitive. These are different output representations of the same unmodified
NURBS source, not polygonal source input.

Adjacent source spans, including the closing seam when endpoints coincide,
require exact positional agreement and positively aligned nonzero tangent
rays. Kinks and unresolved output endpoint agreement are typed refusals.
Output join qualification is explicitly `ProjectiveC0`; it is not equality of
all homogeneous gauges or a tangent-continuity certificate. Per-output-span
approximation bounds are retained. The `nurbs_offset_failure` adapter carries
source-span failure context into the frozen treatment API.

This adapter remains a curve operation: it does not prove global offset
injectivity or construct a treated solid. It does not admit periodic or
unclamped knot vectors, and its approximation budget is capped at 1 micrometre.

For profile assembly, `exact::nurbs::align_endpoint_weights` multiplies each
homogeneous Bezier span by the positive scalar polynomial
`(1-t)/w_start + t/w_end`, then normalizes all spans in one integer gauge.
This preserves the Euclidean curve **at the same parameter**, including its
original knot-domain provenance; it raises the represented degree by one.
It makes coincident endpoint controls identical for radial-interface assembly.
Replacing only an endpoint weight would change the curve and is not used.
Overflow remains an explicit refusal. This is an exact representation change,
not tolerance-based fitting or source polygonization.

### Actual NURBS sketch input (phase-two subset)

`sketch_layers_v2` now accepts `outer: {id, nurbs_entities: [...]}`. Each
entity supplies `id`, `degree`, integer `knots`, and integer homogeneous
`controls: [[xw,yw,w], ...]`. Weights must be positive; curves are clamped;
source degrees are 1–5. `base_operation_id`, `height_mm` and empty
`operations` are required. See
`tests/references/nurbs_profile_lineage_v2.recipe.json` for an asymmetric-weight,
nonuniform-knot closed rational circle.

This route admits one convex/common-kernel outline with at least three
extracted spans. It reuses the certified profile extrusion, without replacing
source curves by chords. A positive polynomial homogeneous gauge aligns join
weights without changing the curve or its parameters. Source controls/knots
remain in the recipe, and lateral faces carry original entity IDs and exact
oriented subintervals. Missing lineage, invalid knots, unsupported operations,
overflow and unresolved certificates are refusals. Multi-loop pockets and
concave/layered rational arrangements are not implemented by this slice.

This is input/provenance work, not authorization or qualification of volumetric
fillets or chamfers. Those remain gated by the expanded construction plan.
