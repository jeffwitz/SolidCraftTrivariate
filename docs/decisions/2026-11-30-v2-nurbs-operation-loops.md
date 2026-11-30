# Decision: rational NURBS loops in `sketch_layers_v2` operations

**Date:** 2026-11-30
**Owner request:** JFW asked for the multi-loop curved-section limitation to
be removed directly on `main` (session of 2026-11-29/30).

## Change

`sketch_layers_v2` recipes may give any loop either as an exact integer
polygon (`vertices` plus `entity_ids`, as before) or as `nurbs_entities`
(the same entity format already accepted for the outer loop). Operation
items then carry `id`, `operation_id`, `operation`, `z_interval_mm` and
`nurbs_entities`. `height_mm` and z intervals are read as exact decimals.

No new family or schema name is introduced. Models produced by the new route
keep `schema: sketch_layers_v2`, store the source recipe in
`source_recipe_v2`, and are recognized by
`partition_plan.method = exact_nurbs_collar_on_polygon_planner`.

## Routing

The route is chosen by recipe structure only: v2 family, a non-empty
operation list and at least one NURBS loop. Outer-only NURBS recipes keep the
existing convex profile route so that its published tests and oracles are
unchanged; moving them to the collar route (which also admits concave
outlines) is a follow-up that requires porting those tests.

## Consequences

- Curved operation loops are currently admitted only as full-height
  removals; the restriction and its cause are recorded in
  `docs/blockers/2026-11-30-two-sided-curved-loops.md`.
- The spatial Jacobian certificate accepts the tensor degrees `[3,2,1]`,
  `[2,3,1]` and `[3,3,1]` (same interval algorithm, wider admitted list).
