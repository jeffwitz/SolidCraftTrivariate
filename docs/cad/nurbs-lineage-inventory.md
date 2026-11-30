# NURBS provenance and edge-treatment inventory

Snapshot reviewed: `cea5fd6bdf21a92f9bb75ffd9cb1b70058f642a2` (`/tmp/sct-integration`).
Comparison point requested: `3469d55`. Related lineage branch: `248f694`
(`codex/design-brep-profile-lineage`). The initial snapshot was a read-only
inventory. The phase-two supplement records the implementation slice and its
limits; it makes no generic edge-treatment claim. The newer intake supplement below supersedes its v2 spline-input limitation.

## Current NURBS and provenance paths

| Area | Existing code to reuse | Scope and limit |
|---|---|---|
| Knot extraction | [`src/nurbs_curve.rs`](../../src/nurbs_curve.rs), `BezierSpan`, `extract_bezier` | Exact knot insertion and extraction for clamped degree 1–3 curves, with rational homogeneous controls and original parameter intervals. It does not supply design lineage or an offset. |
| Paired-strip construction | [`src/nurbs_extrusion.rs`](../../src/nurbs_extrusion.rs), `extrude_strips` and its exact Bernstein sign helpers | Admits paired curves only under common rational x-map/weights, strict separation, and monotone x conditions; certifies positive Jacobian for that strip class. This is an extrusion primitive, not general edge-treatment construction. |
| Imported spline support | [`src/spline_support.rs`](../../src/spline_support.rs), `parse_curve`, `eligibility_report`, `known_curve_sources` | Parses and audits bounded imported spline support and source relations. Eligibility is not a design-face lineage map and does not make unsupported carriers selectable. |
| Crossed NURBS sketch | [`src/nurbs_cross.rs`](../../src/nurbs_cross.rs), `NurbsCurve2`, plus `src/nurbs_cross_json.rs` | Separate profile construction path; useful for exact curve/profile geometry and tests, but it is not wired to the frozen edge-treatment request API. |
| Builder-authored polygon IDs | [`src/sketch_arrangement.rs`](../../src/sketch_arrangement.rs), `LineageKey`; `src/sketch_layers_json.rs` v2 validation | Explicit operation/entity identifiers are carried through the polygon arrangement. This is the strongest current provenance pattern; do not infer identities from patch coordinates or block IDs. |

At this snapshot the model audit and exporters still distinguish V-rep
boundary patches from design faces. `docs/STATUS.md` explicitly leaves the
design-B-rep grouping, exact carrier proof, bidirectional `DesignTopologyMap`,
record writer and sidecar unresolved. Existing NURBS curve extraction or strip
certification does not close those gates.

### Phase-two recheck on `154bddf`

The v2 sketch parser still represents loops as integer vertices. `SketchLoop`
has no rational-curve entity variant, and `sketch_layers::edges` emits only
straight endpoint pairs. Its arrangement and partition planner therefore have
no call site for `extract_bezier`; adding an entity ID beside a polygonal
chord would identify the wrong carrier. The current `nurbs_partition` option
only changes how the already polygonal, bilinear block partition is assembled
into trivariate patches. Such patches may now retain exact builder lineage per
source cell and exterior side, but this is NURBS patch assembly, not NURBS
curve input or spline-edge treatment.

The existing `face_profile_extrusion` path does contain a builder-time route
for rational spans. The phase-two slice adds optional lineage to that existing
family without changing legacy output when the fields are absent.
`curved_ring_section_with_entities` takes one ID per rational Bezier span,
assigns it to both resulting ring halves, and preserves the half-side role.
`build_with_lineage` validates the operation and entity IDs and passes them
into the builder; `face_profile_stock::layers` keeps source tuples aligned
with generated blocks. The builder maps those tuples to emitted exterior
design faces and writes the common
`design_faces[].lineage:{operation_id,role,sketch_entity_id?}` record.
`face_profile_audit::build_recipe` reconstructs the same records from the
persisted operation and entity IDs, so changing either sidecar identity or a
design-face lineage record invalidates replay. This route accepts homogeneous
rational controls as floating input and quantizes them in its existing
normalization layer; it is not the exact integer `NurbsCurve2`/
`extract_bezier` path. The explicit ID list is one item per supplied Bezier
span; repeated IDs are allowed, so multiple consecutive spans from one sketch
entity retain one identity. The stored profile source does not yet preserve
the original NURBS knot intervals or degree-extraction map.

The lineage route currently admits only standalone `operation="tool"`
profiles whose exterior sides all map to identified source spans. It refuses
`add` and `cut` with `LineageUnavailable` because the enclosing stock faces
have no input parent lineage. It also refuses the concave sector fallback in
lineage mode until its source-map orientation and full exterior-side mapping
are separately qualified. Legacy builds without IDs retain their existing
serialized design-face rows.

This slice does not extend `sketch_layers_v2` or
`partition_nurbs_aware` to rational sketch entities. That parser still
requires integer polygon vertices, and the NURBS planner still only assembles
already polygonal bilinear cells. Do not describe that mode as spline-edge
coverage. A future integration may reuse the profile builder's span-level
provenance only after its generated blocks can enter the common v2 planner and
its rebuild audit, without a separate lineage family or schema version.

The current route directly exercises a rational profile builder but does not
use the v2 planner. Integrating it with the current planner requires factoring
the rational profile sector builder into shared block-construction primitives
and feeding those blocks plus lineage into the common v2 audit/serializer. A
different future route would extend the general sketch arrangement to exact
rational Bezier edges and split-span provenance events; that also requires
curve/curve and curve/line event handling. Neither v2 integration has been
implemented or qualified.

## Profile-lineage branch

The branch tip `248f694d84908857ec6d04a69d4eb41b593abcbe` has parent
`041cfa6011f190b439671142c879e20d9e8ac466`, while the reviewed integration contains the later commits `3469d55`,
`fe14ccf`, and `cea5fd6` after that merge base. The branch tip is not a
fast-forward descendant of the current snapshot. Review its ancestry and
complete diff before cherry-picking or rebasing it.

The branch changes are concentrated in profile and circular builders:

- `face_profile_extrusion.rs` adds `source_entity_id` and
  `source_side_upper` to `SectionPatch`, and adds
  `curved_ring_section_with_entities`. This is builder-time provenance and
  exact section subdivision, rather than post-hoc coordinate matching.
- `circular_polygon.rs` and `circular_polygon_json.rs` add source-aware build
  paths for outer profile entities; `polygon_prism.rs` and
  `perforated_prism.rs` thread corresponding IDs for polygon builders.
- `bracket_json.rs`, `face_profile_audit.rs`, `face_profile_stock.rs`, and
  `interchange.rs` carry/serialize the new profile-family version and audit
  metadata. New tests are `tests/design_lineage_profile_and_circular.rs` and
  expanded `tests/face_profile_extrusion.rs`.

Important qualification limit: the branch's `face_profile_extrusion::build`
still creates its certificate design-face entries from exterior incidence
with the coarse role `profile_tool`; the builder source IDs on section patches
are not themselves proof that each emitted V-rep patch has exactly one
`(operation_id, role, sketch_entity_id)` lineage tuple. The branch therefore
provides reusable source provenance inputs and propagation work, not a
complete design-B-rep/edge identity implementation. Also preserve the active
contract's rule that one patch spanning several entities must be partitioned
exactly or refused.

## Frozen edge-treatment API and callers

[`src/edge_ops/mod.rs`](../../src/edge_ops/mod.rs) declares the frozen request
and result surface: `EdgeTreatmentRequest` carries an audited operand,
persistent selection, operation, geometry-first CAD mode and optional
approximation override; `EdgeTreatmentOutcome` is complete acceptance with a
report or a typed atomic refusal. Analysis status is deferred and cannot gate
the geometric operation. Reports include curve class, exact/approximate
status, certificates, singular sets, changed blocks, knot-closure size and
volume change.

Graph call/in-degree inspection at this snapshot finds no production caller
of `EdgeTreatmentRequest` or `certify_general_offset`; there is no dispatcher
that turns the frozen request into a generic audited-complex operation. The
existing live plugin route is separate:
`plugins/solidcraft-trivariate/src/selected_edges.rs::apply` calls its local
`apply_kernel_treatment`, which performs the earlier selected edge flow. Do
not treat this existing plugin call chain as use of the frozen API. Before
phase two, add a kernel entry point that consumes the frozen type, resolves
selection against the audited complex, constructs a whole candidate, audits
closure/coverage, and returns `EdgeTreatmentOutcome` atomically.

## Exact arithmetic and offset inventory

- [`src/constraint_system.rs`](../../src/constraint_system.rs) owns the
  checked, canonical `Ratio` type and checked rational arithmetic used by
  knot extraction and the edge-curve predicates.
- [`src/exact.rs`](../../src/exact.rs) owns shared integer GCD/normalization,
  homogeneous net comparison/elevation and whole-span homogeneous quadratic
  identity checks. Reuse these rather than adding another local polynomial or
  normalization implementation.
- [`src/edge_ops/curves.rs`](../../src/edge_ops/curves.rs) exactly classifies
  lines at any degree and quadratic circular arcs using homogeneous
  identities. It classifies frame fields by coefficient equality. Its
  `certify_general_offset` currently always returns `Refused` because no
  continuous-domain offset-deviation certificate exists.
- [`src/edge_treatment.rs`](../../src/edge_treatment.rs) has exact line and
  circular-arc fillet/chamfer control constructors for the orthogonal prism
  primitive. These routines are not a general rational-curve normal/offset
  method and have fixture/class restrictions.
- [`src/face_profile_concave.rs`](../../src/face_profile_concave.rs)::`offset`
  is a floating-point planar polygon offset helper for a profile partition;
  it is not an admissible certified offset of a general NURBS curve.
- [`src/s3_offset_rail.rs`](../../src/s3_offset_rail.rs) constructs and
  certifies two named S3 lip rails with interval/Taylor bounds. This is a
  family-specific certified rail, not a reusable general curve-offset
  operator. Keep it as an example of whole-span certification structure, not
  as generic admission logic.

The numerical obstruction remains the one recorded in
`docs/results/s3-native-edge-feasibility.md`: a rational source curve does not
generally have a rational unit normal or exact rational offset. Exact
construction is appropriate only when the required normal and offset lie in
the admitted coefficient field. Otherwise the offset phase needs a rational spline
approximation and a proven continuous-domain deviation bound under the
request's `APPROX` contract. Sampling or the existing source-curve fit is not
that certificate.

## Phase-two blockers and handoff

1. **Rebase/review lineage work.** The profile-lineage branch predates
   `3469d55` and the current `fe14ccf`/`cea5fd6` fixes. Reconcile the full diff
   rather than merging the branch as-is. Confirm operation IDs as well as
   entity IDs reach every exterior patch, including cuts, floors, and circular
   walls; retain exact subdivision or typed refusal when spans cross entities.
2. **Wire the frozen API.** Implement a generic request dispatcher over the
   audited block complex, not a recipe-family audit. Keep the plugin adapter a
   selection/translation layer. Verify the API request and legacy live route
   converge only after selection identity maps to stable design topology.
3. **Build treatment lineage.** New treatment faces need
   `(treatment_operation_id, treatment, chain_id)` provenance, while adjacent
   original faces retain their original lineage. A treatment patch must not
   acquire identity from geometry alone.
4. **Finish exact/approximate curve path.** Reuse shared `Ratio` and `exact`
   helpers, extended with arbitrary-precision polynomial arithmetic. The
   construction consumes the offset and its bound without curve-type dispatch.
   General rational offsets remain a typed
   `OffsetNotCertifiable` refusal until the continuous-domain approximation
   proof exists. Do not bring in duplicated branch-local gcd/polynomial math.
5. **Qualify complete body and exported identity.** Local map regularity is
   insufficient: certify exact shared traces, closure, orientation and
   material coverage, then preserve bidirectional design/V-rep maps and the
   host identity lifecycle required by the active design-B-rep contract.

No commit or full CI was performed in this phase-two slice. The polygonal
patch lineage and standalone rational profile-tool lineage changes described
above are implementation work; they do not qualify NURBS sketch entities in
the v2 partition planner or generic edge treatments.

## Actual NURBS intake at `0450adf`

The shared `src/exact/nurbs.rs` extractor admits clamped degrees 1–16 with
bounded control counts and exact BigRational knot insertion. It is used by
`src/edge_ops/offset_nurbs.rs` and the restricted v2 profile input, rather than
extending the older degree-three strip implementation. The offset adapter
retains source domains and accepts only qualified tangent joins.

`src/face_profile_nurbs_input.rs` now accepts one closed convex outline in
`sketch_layers_v2`, using source degrees 1–5 and explicit NURBS entity IDs.
Original knots and homogeneous controls survive replay. Endpoint gauge
alignment can increase the internal degree by one without changing geometry;
internal degree six is permitted only if the unchanged certificate passes.
Cut loops, layered operations and concave rational arrangements remain open.
See the source fixture and independent boundary oracle in `tests/references/`.
