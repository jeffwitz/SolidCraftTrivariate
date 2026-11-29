# Blocker: polygon sketch lineage lacks stable source-entity IDs

**Kind:** Capability blocker for WP-L1 polygon-planner lineage
**Reviewed base:** `73bd582767a6c632c2aca0e2d8df12c43f0edba3`
**Status:** No production lineage change made; the polygon planner remains a valid V-rep builder.

## Required outcome

WP-L1 requires every exported boundary patch to carry the operation, role and
source sketch-entity identity assigned by the builder. `LineageUnavailable`
is the required outcome when an entity identity cannot be supplied. The
planner's geometric partition and its existing certificates must remain
unchanged.

## What the current input contains

`src/sketch_layers.rs` defines `SketchLoop` with only a loop `id` and an
ordered `vertices` list (currently around lines 15–18). `SketchLayers`
represents Boolean history as `Option<Vec<bool>>`, so the ordered material
operations have no explicit persistent IDs. In `src/sketch_layers_json.rs`,
`curve` reads only `id` and `vertices`; the parser accepts no segment/entity
IDs. For Boolean operations it retains the operation kind and the contour,
not a separate operation identity.

The planner creates temporary arrangement IDs in
`src/sketch_quads.rs::footprint_segments` as
`boundary/{loop_id}/{index}`, where `index` is the edge's ordinal in the
input vertex list. That ordinal changes when the same contour is cyclically
rotated or reversed. Existing contour-cycle tests establish identical
geometric blocks and controls, not persistent per-entity identities. These
temporary planner IDs therefore cannot be promoted to semantic sketch IDs.

The SolidCraft timeline parser already sees stable source IDs on sketch curves:
`src/solidcraft_sketch_features.rs::sketch_loop` reads each curve's `id` into
`Line.id`. That information is not carried into `SketchLoop` or the generic
polygon `SketchLayers` recipe path, and it does not solve lineage for
standalone recipes. It is a viable source to connect after the input contract
is approved.

## Approaches considered

1. Reuse the loop ID plus raw segment ordinal. This changes identity under
   cyclic/reversed input normalization even while the generated V-rep remains
   identical, so it can silently change design-face names.
2. Match arrangement edges back to recipe geometry and manufacture a stable
   ID from coordinates or canonical geometric ordering. This violates the
   contract that identity comes from source entities, not coordinates, and
   cannot distinguish intentionally separate coincident/tangent entities in
   the general case.

Neither approach satisfies WP-L1. Do not implement either as production
lineage.

## Consequence for faces

The builder can classify cap start/end and pocket-floor roles from its layer
and operation context, using the addendum's recipe operation-index convention
once base/cut index semantics are frozen. This is not enough to claim a
complete design map. Lateral stock faces and cut/bore walls need one stable
source entity per profile segment. Without those IDs, the affected model must
remain valid as a V-rep and design export must return `LineageUnavailable`;
partial cap-only lineage must not make the body appear design-exportable.

## Input-format decision and implementation state

The owner approved the strict v2 input contract in
`docs/decisions/2026-11-29-sketch-lineage-input-v2.md`. Backward-compatible
migration is explicitly out of scope. The v2 contract provides:

- a stable `operation_id` for the base and each feature operation;
- one stable `entity_id` for each directed sketch segment, attached to the
  segment joining the corresponding source vertices;
- a rule that geometric transforms preserve these IDs and that a cyclic
  rotation or reversal of an input loop carries the IDs with their segments;
- legacy behavior: inputs with no IDs continue to build and audit the same
  V-rep, but carry no design lineage and return `LineageUnavailable` for
  design B-rep or semantic host-selection export.

Each loop has a required `entity_ids` array with exactly one ID per edge
`(vertices[i], vertices[(i+1) % n])`; the base extrusion and each material
operation carry their own required operation ID. Validation rejects missing
or duplicate IDs and wrong cardinality. Legacy v1 input remains outside the
semantic design-export contract and receives no generated IDs.

The decision blocker is resolved; the implementation blocker remains. Thread
IDs directly from the parsed v2 recipe or SolidCraft curve IDs into the
planner's source arrangement and then to each boundary patch. Qualify with
cyclic/reversed loop inputs that preserve the paired entity IDs, plus
translation, axis-permutation, rotation and scale copies.
