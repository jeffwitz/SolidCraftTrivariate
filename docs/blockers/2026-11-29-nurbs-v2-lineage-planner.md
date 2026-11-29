# Rational sketch entities in `sketch_layers_v2`: planner integration blockers

**Kind:** Capability analysis
**Reviewed base:** `cea5fd6` plus the phase-two profile-lineage slice in the
current integration worktree
**Scope:** Read-only planner analysis and a preflight integration test. This is
not a statement that rational curves cannot be arranged or partitioned.

## Update: standalone NURBS intake implemented

The restricted route proposed below now exists in
`src/face_profile_nurbs_input.rs`. `sketch_layers_v2` accepts one closed convex
`outer.nurbs_entities` outline with explicit IDs, integer knots and positive
homogeneous controls (source degrees 1–5). Exact extraction and endpoint gauge
alignment preserve its rational boundary. Original source intervals survive
half-span subdivision and orientation reversal; replay audits check the model.
This supersedes the polygon-only and lost-domain findings **for this route**.
The polygon arrangement itself is unchanged: cuts, multiple loops, concave
profiles and layered rational arrangements remain unsupported. Degree-six
internal gauge alignment remains subject to the existing Jacobian certificate;
an unresolved result is refused, not accepted.

## Original finding

The existing rational profile-tool builder is enough to construct and classify
a single admitted convex outline without introducing a general curve
arrangement or a new partition algorithm. The test
`tests/edge_profile_preflight.rs` builds a rational circle tool from four
Bezier spans carrying one repeated source entity ID. It verifies the shared
operation/entity lineage produces exactly two semantic cap-to-wall `C` chains
and that `treat_edges` returns the original operand with the expected atomic
`SectionPlannerRefused` result.

This is a narrow standalone-tool route. It does not make the existing
`sketch_layers_v2` loop or `partition_nurbs_aware` accept NURBS sketch curves.
The planner's NURBS mode assembles already-built bilinear cells into NURBS
patches; it is not a rational curve input path.

## Concrete blockers

1. **The v2 loop type is polygon-only.** `src/sketch_layers.rs::SketchLoop`
   stores `id` and `vertices: Vec<[i32; 2]>`. The JSON `curve` function in
   `src/sketch_layers_json.rs` parses only `vertices`. `edges` emits straight
   endpoint pairs, and `validate` performs integer polygon checks for
   orientation, self-intersection, containment and contact. There is no
   rational-curve loop or span-event representation.
2. **Current sketch IDs are segment IDs.** `SketchLineageInput` stores one
   entity ID per directed polygon edge; `validate_entity_ids` checks the count
   against `vertices.len()`. A NURBS sketch entity may extract to multiple
   Bezier spans, so IDs must belong to the original entity and repeat on each
   extracted span. Treating each span as a separate entity would fabricate
   design topology.
3. **The planner consumes only line arrangements.**
   `partition_nurbs_aware` calls the same polygon `partition` /
   `partition_from_graph` path, then chooses cell separators and calls
   `sketch_nurbs::assemble`. The assembler receives trilinear cell controls;
   it does not receive source sketch curves. `nurbs_curve::extract_bezier`
   exists and returns exact integer homogeneous controls plus
   `BezierSpan.interval`, but this v2 path does not call it.
4. **The profile-tool input loses source parameters.**
   `FaceProfileExtrusion.spans` is `Vec<Vec<[f64; 3]>>`, already-extracted
   homogeneous Bezier control rows. The builder rounds them on its existing
   coefficient lattice and certifies that reconstruction error. Its
   `source_entity_id` metadata tracks the entity but not the original knot
   interval. It splits each source span at one half, so preserving a proper
   `extract_bezier` domain requires mapping each generated half patch to the
   exact half of the original interval. Without that interval map, audit
   replay and later design-face/edge topology maps cannot prove which original
   curve subdomain owns a patch.
5. **A standalone tool is not a layered Boolean planner.** The profile stock
   helper can form a bounded stock around one profile operation, but complete
   v2 recipes can contain several add/remove operations, z intervals, guides,
   nested or interacting cuts, and shared layer interfaces. The current
   lineaged profile builder refuses stock `add`/`cut` with
   `LineageUnavailable`: the stock boundary has no parent operation lineage.
   Routing such a cut around the v2 planner would leave existing stock faces,
   cut walls and adjacent layers without a common exact interface and
   provenance map.

## Minimal next implementation path

Keep the existing `sketch_layers_v2` family and polygon path intact. Extend
that schema with an explicit curve-entity alternative on a loop, for example
an ordered list of `{id, degree, knots, controls}` records, where `id` is the
source sketch entity ID and controls/knots follow the existing exact
homogeneous NURBS input contract. Do not assign new IDs to extracted spans.

For the first class, admit only one standalone convex outer outline and no
Boolean operations, internal loops or layer transitions. In
`sketch_layers_json::parse`, call `nurbs_curve::extract_bezier` for every
entity and retain `(entity_id, original_interval)` on each emitted span. In
`sketch_layers_json::build`, route that restricted case to the existing
profile-tool construction, not to `partition_nurbs_aware`. Add a typed
span-based builder entry point that consumes exact extracted controls and
interval metadata rather than converting the source to f64 first. Propagate
the exact source interval through the builder's half-span subdivision and
attach the existing common `design_faces[].lineage` key. Rebuild the model
from the original v2 recipe, including knots and IDs, during audit.

Relevant existing files:

- `src/sketch_layers.rs`: loop representation and polygon-only planner
  preconditions.
- `src/sketch_layers_json.rs`: strict v2 parsing, lineage validation, build
  and audit route selection.
- `src/nurbs_curve.rs`: existing exact NURBS-to-Bezier extraction and source
  intervals; reuse it rather than making a local copy.
- `src/face_profile_extrusion.rs`: convex profile tool construction and
  subdivision points where source intervals must be carried.
- `src/face_profile_lineage.rs`: common design-face lineage serialization.
- `src/face_profile_audit.rs` and `src/interchange.rs`: deterministic rebuild
  and audited dispatch for the extended v2 recipe.
- `src/face_profile_stock.rs`: defer layered stock/cut composition until
  parent stock lineage and shared interfaces are available.

After the standalone case passes its v2 recipe replay and lineage tests, the
next planner increment can generalize the current straight-edge graph to
mixed line/rational-Bezier boundaries. That increment needs certified
curve/curve and curve/line event isolation, source-interval subdivision,
operation-side containment, shared-trace construction and exact interface
conformity. Only then should rational entities be admitted to arbitrary v2
layered pockets or multiple operations. Until then, return a typed refusal
for those combinations rather than approximating them as chords or routing
them through the polygon planner.

## Evidence and limits

The preflight integration verifies lineage consumption, semantic class
identities and atomic volume-gate refusal for one exact rational-circle
profile case. It does not qualify a v2 NURBS loop schema, knot-interval
replay, arbitrary splines, concave profiles, stock Boolean lineage, multiple
layers, or a rational-curve arrangement. No mathematical impossibility is
claimed; those are missing representation and planner capabilities.
