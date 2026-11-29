# Black-box validation plan for `sketch_layers_v2`

**Kind:** Capability validation procedure. **Status:** V-rep build/audit assertions are frozen. Design-B-rep export and legacy export-refusal checks await Luna-B's public CLI contract. This oracle does not inspect kernel implementation.

## Frozen inputs

The machine-readable protocol is `tests/solidcraft_direct_records/v2_cli_validation_plan.json`. It embeds four recipes from `polygon_topology_manifest.json`, records canonical recipe SHA-256 values, and imports independent expectations from `polygon_topology_expected.json`. The cases cover an empty prism, a rectangular through-hole, a blind pocket, and two through-holes plus a pocket. Each directed segment and operation has an explicit source ID.

## Phase A: V-rep build and audit

Build each v2 recipe with `cargo run --quiet --locked --offline -- build <recipe.json> <model.json>`, then run `cargo run --quiet --locked --offline -- audit <model.json>` and retain its JSON stdout. These commands qualify the constructed and audited V-rep only. They do **not** establish design-face grouping, design edges/vertices, design B-rep ownership, or export behavior.

In `model.json`, `design_faces[]` currently denotes exterior V-rep patches. Verify that every row has a complete lineage key and a unique `(block, side)` owner; compare its distinct lineage-key set with the recipe oracle. Multiple V-rep patches may share one lineage key, so this check does not count design B-rep faces. Compare the V-rep audit and its volume with the independent recipe measures, without treating V-rep block topology as design topology. Keep stdout, stderr, exit status and input/output hashes.

Run loop cyclic rotations and reversals with entity IDs carried along with their directed segments, an in-plane quarter-turn, a translation, and uniform scale by two. Verify lineage and topological invariance; lengths scale by 2, areas by 4, and volume by 8. The recipe family does not express arbitrary 3D axis permutations, and half-scale is omitted because the frozen integer coordinates include odd values.

## V-rep checkpoint result

The confirmed public build/audit procedure has been exercised on the four fixtures and invariance set. The measured V-rep-only result is documented in [design-brep-v2-cli-vrep-results.md](design-brep-v2-cli-vrep-results.md), with per-run hashes and captured model/audit artifacts under `tests/solidcraft_direct_records/vrep_evidence/`. This checkpoint leaves design-B-rep export and legacy export refusal open.

## Phase B: design-B-rep export (pending)

Do not infer a design export command from `build` or `audit`. Once Luna-B publishes the stable public export invocation and output schema, run it against all four audited v2 models. Check design face lineage, design face/edge/vertex/loop/shell/genus counts, bidirectional patch ownership, exact volumes, available surface/edge measures, and an independent Euler-Poincare calculation. The expected values are frozen in the plan.

The 111 v1 corpus recipes must be built through their legacy-compatible path, then passed to the **design-B-rep export** command. The expected result is typed `LineageUnavailable`, with no partial or replacement output. Generic V-rep `audit` is not the refusal test. Until the design-export command is confirmed, no v1 refusal or design-B-rep capability is claimed.

## Boundaries

This protocol covers only the four frozen 2.5D polygon cases and representable transformations. It does not qualify SolidCraft `ImportRecords`, periodic seam encoding, NURBS curves, Boolean intersections, or multi-support bodies.
