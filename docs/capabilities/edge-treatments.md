# Native trivariate chamfers and fillets

**Status:** active implementation contract, updated 2026-12-01
**Plan:** [edge-treatments-plan.md](../cad/edge-treatments-plan.md)
**Project status:** [../STATUS.md](../STATUS.md)

## Rational-normal offset foundation

The [NURBS treatment plan](../cad/edge-treatments-nurbs-plan.md) retains
integer homogeneous storage and uses arbitrary-precision rational arithmetic
for the new offset identities. `edge_ops::offset::offset_planar_bezier`
constructs a planar offset when the hodograph squared norm is an exact
polynomial square with a certified positive normal length. It preserves the
input parameter interval and returns positive integer homogeneous controls,
an exact zero deviation bound, or a typed layer-level refusal.

This is an algebraic primitive, not solid admission. Offset approximation and
local curvature diagnostics are available as separate primitives below. Global
self-interference, junctions, NURBS lineage completion and volume/plugin
construction remain pending. New volume construction is geometry-first under
D4 and may use declared collapsed parameter boundaries when the physical
solid remains valid.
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

Requests in `RegularityMode::Analysis`, multiple selected chains, closed or
segmented physical edges, non-orthogonal frames, asymmetric chamfers and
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

The night campaign's circular-bore witness confirms that both closed cap rims
are classified as class C and that the source complex's integrated volume
matches the analytic through-bore volume. `treat_edges` still refuses a rim
with `UnsupportedEdgeClass`: it needs an ordered closed-chain constructor that
builds the per-span treatment band and preserves shared traces. The separate
NURBS offset adapter has an exact rational-circular-span test, but it does not
construct or audit a 3D treated complex. See
[`2026-12-01-circular-cap-rim.md`](../blockers/2026-12-01-circular-cap-rim.md).

The night campaign also exercises the remaining refusal paths through the
public API: a blind-pocket floor/wall edge (class F), a face selection that
expands to multiple cap edges, and cross-entity tangent-chain expansion all
return typed refusals with the original operand unchanged. These checks make
the current admission boundary explicit; they do not qualify those classes
for treatment.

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
host-only operation visibly changes the body to `host only`. Mechanical
solves accept native bodies only. A native refusal is never replaced by a
host operation without an explicit user choice and status change.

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
