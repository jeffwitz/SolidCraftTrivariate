# Section history model embedded in host bodies (2026-12-06)

Status: **provisional, pending owner approval.** Applied on branch
`claude/few-patch-sections` under the owner's instruction of 2026-12-06 to
integrate the plugin without further questions; not merged to `main`.

## Context

Owner decision B (`docs/plans/2026-12-05-few-patch-edge-treatments.md`):
a vertical edge treatment rewrites the section contour and the body is
replanned (ring planner, conforming, certified). The plugin must persist
enough to replay, replace and undo treatments after save and reopen.

## Decision

The model embedded in the STEP of a native body built by the ring planner
is a section history:

```json
{"schema": "section_history_v1",
 "base": <sketch_layers_v2 recipe>,
 "treatments": [{"contour": id, "first": id, "second": id,
                 "operation": {"kind": "fillet", "radius_mm": [n, d]}
                            | {"kind": "chamfer", "setback_first_mm": [n, d],
                               "setback_second_mm": [n, d]}}]}
```

- Treatments name their corner by the persistent ids of the two sketch
  entities meeting there; replay is from the base, in order.
- The body is never stored: it is rebuilt and its split-edge STEP must
  equal (DATA section) the host import before any edit (operand check).
- A treated profile entity carries `corner_treatment: {between,
  operation}` in the replayed recipe (explicit lineage; ids are never
  interpreted).
- Host picks: an edge is named by its two host faces, whose ordinals are
  the split-edge STEP face order; the faces' design regions give the
  sketch entities. The resolved corner is verified geometrically: the
  edge is vertical and its endpoints lie on the exact corner within
  `tolerance::host_match(QUANTUM)` (the host reports no tessellation
  tolerance; vertical edges are exact segments between STEP vertices
  written with 17 significant digits).
- Undo and redo are the host's timeline undo of the import feature edit.
- No compatibility layer: other schemas are refused by this path.

## Plugin routing

- `build-recipe` takes `planner: rings | legacy` (default `rings`). With
  `rings`, a `sketch_layers_v2` recipe with a sharp rim becomes a section
  history; when the ring planner refuses, the legacy builder runs and the
  reply carries `planner: legacy` and `ring_planner_refusal`.
- `legacy` keeps the embedded-operand path, which alone supports cap and
  rim treatments (horizontal edges), face extrusions and through-cuts on
  treated bodies; `scripts/check_solidcraft_embedded_edges.py` pins it.
- Fillet and chamfer on a section-history body: one vertical edge per
  call; a new corner adds a treatment, a contact edge of a treatment
  replaces it (later treatments replayed); refusals leave the feature
  unchanged.
- The native-only publication policy (`commands::verify_solid`) accepts a
  section history when its rebuilt split-edge STEP equals the published
  STEP data.

## Validated in SolidCraft (2026-12-06, MCP, package from this branch)

| Step | Volume (mm^3) | Expected |
|---|---|---|
| gen03 L (40x14 + 14x22, h 6) | 5208 | 868 x 6 |
| fillet r 1 at (40, 14) | 5206.712389 | - (1 - pi/4) r^2 h |
| chamfer 1 at reentrant (14, 14) | 5209.712389 | + 0.5 x 1 x 1 x 6 |
| replace fillet by r 2 (chamfer replayed) | 5205.849556 | 5208 - 5.150444 + 3 |
| undo / redo | 5209.712389 / 5205.849556 | previous states |
| after undo: chamfer 2 at (0, 36) | 5197.712389 | - 12 |
| save, reopen, fillet r 1.5 at (0, 0) | 5194.815264 | - 2.897125 |
| oversize fillet r 50 | unchanged, `section_treatment_size_exceeds_edge` | refusal |
| cap edge picked | `section_pick_not_a_wall` | refusal |
| gen19 fillet r 0.5 at hole corner (31, 7) | 6485.805329 -> 6486.234533 | + 0.429204 |
| gen17 fillet r 0.5 at reentrant (56, 36) near the holes | 37234.831974 -> 37235.475779 | + 0.643806 |

Every body: one closed solid. The host reports "faces turned over" for
every `same_sense = false` face of all exports (also the legacy ones,
known since 2026-11-25); the split faces point out of the material
(`split_faces_point_out_of_the_material`).

## Needed from the owner

Approval of the schema, of `planner: rings` as the default of
`build-recipe`, and of the scope (vertical edges only on ring bodies).
