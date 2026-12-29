# Native NURBS volume editing: migration contract

Kind: Capability.
Status: the embedded straight-edge route implements these parent operations,
incidence, persistence and edit gates in `main` (integrated from
`codex/nurbs-curved-edge-treatments` at `5d088b4`, 2026-12-02). General
curved-edge, full builder and host migration remain incomplete; see the
[integration report](../cad/embedded-edge-operations/validation.md).
Integration base: `main`, `300e68466ef76283363688890370446d31a38464`.
Policy: [preserve logical NURBS parents](../decisions/2026-12-01-native-nurbs-parents.md).

The [single-volume decision](../decisions/2026-12-20-single-compiled-volume.md)
amends D6 for migrated constructors. The [explicit compiled sweep](canonical-sweeps.md)
plans the parents from the complete definition and replaces that definition
atomically. The incremental editing rules below apply to unmigrated features.

## Intended behavior

A native body owns persistent rational tensor-product volume parents. An
operation inserts knots, elevates degree and updates controls in those parents.
It may extract Bezier cells for proof or evaluation without replacing the
body's canonical parent topology by those cells. Persistent splits are explicit,
reasoned events under the policy above.

The migration must retain existing physical knot-placement methods where
applicable. It must not preserve global cut propagation merely because that
was how the Bezier implementation maintained whole-face conformity.

For the [curved hex analysis copy](curved-hex-analysis.md), temporary closure
does not prescribe a mechanical mesh. Analysis subdivisions and replacement
cavities must not become persistent parents. Preserve exact boundary windows
and reverse design lineage.

## Baseline code reused by the migration

| Component | Existing implementation | Reuse and remaining work |
|---|---|---|
| Tensor parent data | `spline_support::TensorSupport` | Degrees, knots, lattice shape, controls and source restrictions exist; separate the reusable geometric parent from analysis/recovery metadata. |
| Assembly | `nurbs_tensor_assembly::C0Tensor`, `assemble_cover` | Exact oriented tensor assembly and subface maps exist; preserve as import/compatibility operations, not the mandatory path after every edit. Current C0 grids and degree limits are bounded. |
| Restricted native treatment | `edge_treatment_complex::ColumnNurbs`, `build_selected_nurbs` | Parent-preserving two-span assembly and serialized knots already exist. Generalize the representation and reusable operations, not its fixture/family dispatch. |
| Knot simplification | `nurbs_knot_reduction` | Exact degree-one removal provides a verified baseline; general removal needs its own identities and refusals. |
| Exact extraction | `exact::nurbs`, `parent_field::axis_rows` | Generalize shared exact insertion/extraction to homogeneous four-vectors and three tensor axes. Avoid adding another local arithmetic implementation. |
| Geometry certificates | `spatial_certificate`, structured construction proofs | Evaluate exact extracted cells with parent/domain provenance. Positive Jacobians alone are not global coverage proofs. |
| Design boundaries | `nurbs_tensor_assembly` subfaces and existing design-topology mapping | Represent several design regions on one logical parent side; keep stable operation/entity identity. |
| Regression evidence | Existing source, treatment, replay, volume and STEP oracles | Reuse physical expectations and independent evaluators; change the structural assertions to count parents and derived spans separately. |

`BracketBlock` remains a valid legacy cell and extraction-view type. It must no
longer define the complete capabilities of the editable volume model.

## Architectural interfaces to define before serialization

Names below describe responsibilities rather than freeze a new public API:

- `NurbsVolume`: stable parent ID, degrees, exact knot domains and vectors,
  lattice shape, positive homogeneous controls, geometric provenance.
- `BezierCellView`: parent ID, three parameter intervals, extraction data,
  derived controls, and a reference to the parent revision.
- `BoundaryRegion`: parent side, explicit parameter subdomain/map, design
  face lineage and treatment ownership. A complete tensor face is a special
  case, not the only permitted semantic region.
- `VolumeInterface`: two oriented parent-side regions, their parameter
  correspondence, and the result of exact common-refinement comparison.
- `PartitionChange`: explicit parent replacement with a recorded geometric
  or topological reason. This is absent for ordinary knot refinement.

Knot domains must preserve exact rational insertion positions. An integer
global knot grid is acceptable only if rescaling it is explicit and exact;
rounding a newly computed rational contact parameter is not implicit policy.
Do not silently conflate a normalized local span coordinate with the original
source NURBS parameter domain.

The geometric-parent coefficient type and the persisted JSON representation
must be documented together. The owner policy does not automatically approve
a particular new schema tag, arbitrary-precision wire format or floating-point
tolerance model. Existing readers and replay roots remain readable through an
explicit Bezier-to-clamped-parent adapter.

## Ordered implementation gates

### N1 — Authoritative parent and exact operations

Implement one shared volume type and exact evaluation, knot insertion and
tensor extraction. A Bezier input converts to the clamped single-span special
case with the same parent ID. Validation checks degrees, knot order and
multiplicity, active domains, lattice dimensions and positive weights.

Tests must prove equality of the complete rational map before/after insertion,
including derivatives with the appropriate parameter-domain scaling. Distinct
extracted spans retain exact parent intervals. At least 50 seeded admitted
parents cover nonuniform knots, unequal weights, degree combinations,
translations, proper rotations and uniform scales. Malformed input and actual
arithmetic exhaustion refuse atomically.

### N2 — Incidence independent of stored knot partitions

The first admitted interface class has exact separable affine parameter
correspondences: axis permutation/reversal and affine interval restriction.
General nonlinear reparameterizations and non-tensor face regions require a
separate algorithm or a typed refusal; knot union alone does not solve them.

For each oriented interface, normalize its parameter correspondence, elevate
degrees as needed, and compute the union of knot values using the maximum
required multiplicity. Refine only temporary face views for exact comparison.
Reuse homogeneous-factor normalization where appropriate. Equal geometric
loci with different, unproved parameter correspondences are not interchangeable.

Decisive test: two parents share a face, only one receives an interior knot,
the other parent's serialized data remains byte-identical, and incidence still
passes. Test swapped/reversed axes, different nonuniform knot partitions,
positive gauge changes, mismatched controls and incompatible parameter maps.
No persistent neighbor split or knot insertion is permitted just to pass this
test. Required physical boundary edits are a separate operation.

### N3 — Audit, provenance, persistence and export use the same parent

Certificates consume derived Bezier views and report their exact parent
subdomains. The canonical model, history and replay persist parent knots and
controls, not the extracted audit-cell list. Source entities and design regions
remain independently traceable through refinement and control edits.

The JSON migration must include backward reading, deterministic conversion and
replay tests. Export may use complete multi-span B-spline carriers or bounded
subfaces when design semantics require them. Either representation must retain
the same physical boundary and semantic ownership; STEP export alone does not
prove volumetric coverage.

Host presentation of the split-edge export
(`NurbsBody::export_step_split_edges`, the STEP of a native SolidCraft
import): one face per wall design region and per Bézier cell where a region
spans several cells; every connected set of coplanar faces of one planar
cap design feature (regions normal to the extrusion axis: `cap_end`,
`cap_start`, pocket floors) is written as **one planar face** bounded by
the exact outer and inner loops of the set (`host_planar_faces::group`), so
interfaces between parents are not host edges on a flat cap. Treated caps
(the planar remainder of a cap after a fillet or chamfer) and the cap of a
through-cut body follow the same rule. `split_edge_face_regions` maps every
exported face (host face ordinal) to its design region; a merged cap face
reports its first member, whose feature and role it shares. Wall faces are
not merged (one per parent side). Tests: `tests/cap_face_export.rs`.

The split-edge exporter transports interior knot parameters and region limits
from incident native interfaces to curved boundary traces. Selected spans are
subdivided by exact homogeneous Bézier restriction in the oriented chart of
the curve. Sewing compares complete rational subcurves. This admits
conforming or partially adjoining sides with unequal Bézier partitions when
their common oriented trace maps agree. Parent geometries and design regions
are unchanged. Unmatched edges or inconsistent winding still fail export.
The seeded curved-interface test in `tests/step_rational_straight.rs` exercises
nonuniform knots, oriented and permuted interfaces, scale and placement.

A positive-weight rational Bézier boundary with exactly collinear controls
and distinct endpoints is a straight segment if its projected controls
advance monotonically. If their order reverses, require a second, exact
proof: for any coordinate with nonzero endpoint difference `d`, prove the
polynomial identity `X(t) = (x0 + d t) W(t)` coefficient by coefficient.
Collinearity fixes the other coordinates, and `W > 0` throughout. Thus the
entire curve, not just its locus, is affine. Otherwise the original refusal
stands. Do not apply this test across a knot. Only boundary sewing uses
the canonical pair; no parent, surface clock, regularity classification,
analysis status or tolerance changes. `tests/step_rational_straight.rs`
includes 50 generated cubic gauges, rotated, translated and scaled copies,
and a collinear return with all controls inside the endpoint interval.

STEP boundary orientation is independent of surface orientation. Boundary
loops are serialized in their established topological direction: the primary
loop is `FACE_OUTER_BOUND(...,.T.)`, inner loops are `FACE_BOUND(...,.T.)`,
and `ADVANCED_FACE.same_sense` continues to state whether the geometric
surface normal agrees with the topological face normal. The writer must not
copy `same_sense` into a bound's orientation; doing so reverses the loop a
second time on faces whose surface normal is opposed. This affects only the
derived STEP representation, never the persistent parent controls or knots.
Regression coverage: `tests/boundary_shell.rs` and
`tests/s4_cut_fallback.rs`.

### N4 — Reuse placement, change its target

Separate the existing plan into three kinds of requests:

1. Geometry-driven knot/control requirements in a named parent: contacts,
   support boundaries, degree and multiplicity.
2. Temporary common refinement for interface comparison or certificates.
3. Actual physical interface changes that require coherent neighboring edits.

Transport exact parameters and orientation where needed. Remove any path that
automatically converts category 1 or 2 into persistent child volumes. Preserve
the existing typed refusals, contact/offset error bounds and source intervals.

### N5 — First treatment with preserved parent identity

The owner-approved embedded-edge specification retargets this first gate to
straight extrusion-parallel edges carried by prepared folded parents. See
[the embedded-edge contract](embedded-edge-treatments.md). Cap edges and
vertex junctions follow the separately reviewed three-dimensional templates.
Construct the actual new rational map using inserted knots and control edits.
The before/after parent count and ID must agree. Check the physical fillet or
chamfer profile, unchanged remote boundary, exact interfaces, material volume,
declared singularities and full replay. Under the embedded-edge specification,
treat a second distinct prepared edge, then replace the first treatment on
its original parent; preserve the complete parent identity set each time.

Do not assume that concatenating the current polar tiles automatically gives
a single tensor map. Their adjacency and parameter axes must fit a tensor
lattice. A contact-rail singularity, validity of one cap edit and the exact
continuity at contact are properties to prove for the chosen map, not
consequences of adding knot vectors to a struct.

Only after that gate should the curved-rim constructor be retargeted to the
canonical parents. Existing offsets, contact plans and independent oracles
remain useful. Open ends, non-isoparametric physical contacts and arbitrary
spatial blends retain separate geometric construction requirements.

## Structural acceptance criteria

- A pure insertion changes neither logical parent count nor parent IDs.
- An unchanged neighbor is not rewritten for representation conformity.
- A qualified local edit has no hidden persistent partition change.
- Every justified split exposes its reason, scope and new parent lineage.
- Reports distinguish parents, spans, controls and temporary audit cells.
- Extracted cells are reproducible from the canonical parents; changing a
  derived cell cannot become an untracked change to the authoritative body.
- A source with no internal knots is handled by the same representation as a
  source with several nonuniform knot spans.
- Geometry, volume, exact trace, provenance, replay and STEP gates remain.

Do not claim universal C1 continuity, one chart for every solid, arbitrary
local refinement inside a tensor patch, or automatic resolution of integer
coefficient growth. Smooth extraction can preserve inherited continuity;
raising degree or merging already C0 cells does not itself create that
continuity. Analysis qualification remains deferred under D4.

## Current checkpoint

The earlier implementation contains experimental closed-curved-collar construction and tests
which still persist a Bezier partition. They are retained for reuse and audit,
not marked as completion of N1–N5. Work on enlarging that legacy construction
is paused by the owner's architecture correction. The next accepted operator
must satisfy the parent-preservation gates above.

### Temporary conforming partition diagnostics

`NurbsBody::conforming_partition_shape(budget)` reports the number of spans
on each local axis for every parent before extracting any control nets. It
closes the native rectangular interfaces under their exact affine parameter
maps, including axis swaps and reversals. Distinct rational bounds remain
distinct regardless of separation. Each new coordinate propagates through
its incident interfaces once. The limit counts the sum of tensor-product
cell counts across parents. A refusal reports the required lower bound;
when a transported split exceeds the budget it also identifies the receiving
parent and axis. Trace validation and homogeneous control encoding at
extraction can still fail after a successful partition plan.

## Checked parent coefficient storage

`TensorParent<C>` and its derived `BezierBlock<C>` keep four integer
components per control. Use `WideNurbsVolume` for checked signed i128
or `TensorParent<num_bigint::BigInt>` for unbounded controls. The existing
`NurbsVolume`, `BracketBlock` and body reader keep their i64 contract.
The knot ratios and the legacy recipe dimensions retain their own types.

Use `codec::parse_tensor_parent` with an explicit destination type.
JSON uses the same integer tokens at every width. There is no floating
conversion. A parsed parent must have valid shape, knots and positive
weights. Keep the existing exact operations, including rational evaluation,
knot insertion and removal, elevation, primitive normalization and
extraction. Convert each primitive coefficient with a range check.
Reject overflow, invalid weights and malformed records without changing
the source. No geometric tolerance is involved. Validation is structural.
No regularity, injectivity or field admission follows from storage.

Run `cargo test --locked --test wide_parents --test nurbs_volume`.
Check 60 seeded affine maps under signed axis changes, translations and
scaling against analytic values and derivatives. Check a large integer
token, a nonpositive weight and refinement overflow. Run
`cargo run --locked --example read_tensor -- path/to/*.body.json`
to validate the complete body and re-encode, evaluate and extract each
parent. `WideNurbsBody` stores checked i128 controls. `TensorBody<C>`
shares the native codec and exact interface validator with the legacy
alias. Require full side coverage, structural incidence, consistent
orientation and unchanged JSON in the diagnostic. Refuse mismatched
traces, missing side regions and extraction overflow. Run the existing
50 seeded interfaces with wide gauges and single-unit perturbations via
`cargo test --locked --test nurbs_parent_interfaces`. The [checked column constructor](material-cells.md#checked-wide-construction)
uses these records through the split-edge STEP export. Host paths still
use the narrower alias.

### Reuse of bounded exact geometry work

A validator can retain a validated parent and its extracted spans for
one immutable borrow. The public region and interface checks still
validate their input parents independently. Numeric comparison of stored
rational knots uses their values, including negative values and ranges
where cross-multiplication would overflow. An oriented rectangle can
skip a span only if their open parameter intervals are disjoint.

For C0 tensor nets with full interior multiplicities, each Bezier span
is the corresponding rectangular sub-net in one primitive integer gauge.
Other multiplicities require exact insertion. The shared elevation rule
reduces each coefficient once, keeping the complete homogeneous map.
A single positive constant factor on an entire oriented face net proves
trace equality. Otherwise the existing polynomial comparison applies.
The Jacobian audit can try the outward interval test on smaller spans.
If that test is inconclusive, apply the exact determinant checks.

Use `cargo test --locked --test nurbs_volume --test nurbs_parent_interfaces
--test native_nurbs_body_views`. The two new seeded checks cover 50
partitioned nets with axis permutations, translated parameter intervals,
varying weights and scales, and 50 exact elevation identities checked
against the direct binomial formula, including large signed numerators.
Invalid weights, incomplete side coverage and reduced degrees refuse.
