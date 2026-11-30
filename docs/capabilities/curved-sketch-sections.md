# Curved sketch sections (`sketch_layers_v2` with rational NURBS loops)

**Kind:** Capability
**Status:** implemented 2026-11-30; one-sided curved loops only
**Code:** `src/curved_skeleton/`, shared exact Bezier operations in
`src/exact/bezier.rs`
**Tests:** `tests/curved_skeleton.rs`

## Admitted class

A `sketch_layers_v2` recipe with at least one Boolean operation, in which:

- the outer loop is either an exact integer polygon (`vertices`,
  `entity_ids`) or a closed head-to-tail chain of clamped rational NURBS
  entities (`nurbs_entities`, degree 1 to 5, positive weights). The curved
  outer loop may be convex or not;
- every operation loop is either an exact integer polygon (any `add` or
  `remove` operation, any `z_interval_mm`) or a chain of rational NURBS
  entities used as a **full-height removal** (`remove`, interval
  `[0, height_mm]`): through bores, slots and cut-outs of any closed shape;
- heights and z intervals are exact decimal numbers.

The route is selected by the recipe structure alone (`admits`: v2 family,
operations present, at least one NURBS loop). Outer-only NURBS recipes keep
the earlier convex profile route.

## Construction

1. Exact Bezier extraction of every entity; one consistent homogeneous gauge
   per loop (constant rescaling at interior joints, one exact linear weight
   factor on the lowest-degree span at the closing joint).
2. Loops with fewer than four spans are bisected exactly.
3. **Boundary certificate.** Positive-weight spans lie in the convex hull of
   their Euclidean controls. Non-adjacent spans must have strictly separated
   hulls (separating axes, exact rationals); adjacent spans must meet only at
   their shared endpoint (open half-plane cone test). Conflicting spans are
   bisected until certified or the span budget (64 per loop) is exhausted.
   This proves every loop simple, the loops pairwise disjoint, and each loop
   isotopic to its exact endpoint polygon.
4. **Planner polygons.** Exact loops are used verbatim. Each curved loop is
   replaced by an offset polygon on its material side (integer grid, one
   vertex per joint). Offset edges must strictly clear every span hull
   (`validity::clearance`), and the nesting of the planner polygons must
   equal the exact nesting of the loops.
5. **Topology.** The existing polygon planner partitions the material bounded
   by these polygons, on a grid scaled by `k = lcm(z denominators) * 2^m`
   (largest `m` within the planner range). Its blocks are rescaled exactly.
6. **Collar.** The band between each curved loop and its offset polygon is
   built as tensor blocks of degree `[p, 1, 1]`: the exact restriction of a
   source span, the straight offset edge, two straight radial sides, and a
   homogeneous Coons interior. Planner vertices on an offset edge become
   radial splits; the matching curve parameter is the chord-normal foot,
   rounded to an order-preserving dyadic value and evaluated exactly. Collar
   layers are the planner's global z layers where the collar region holds
   material (Boolean history of the enclosing operations).
7. Every collar block needs strictly positive weights and a positive
   Bernstein-interval Jacobian lower bound (`certify_spatial`). A failing
   span is bisected and the section re-planned (at most 8 rounds).
8. `enumerate_faces` must accept the union of planner and collar blocks as a
   conforming complex.

The geometry is exact on the quantized input: no curve is fitted, sampled or
polygonized. `hausdorff_error_upper_bound_mm` is 0.

## Lineage

Exterior faces carry `(operation_id, role, sketch_entity_id)`:

- curved outer sides: base operation, `lateral`, source entity;
- curved bore sides: their operation, `through_wall`, source entity;
- caps: `cap_start` / `cap_end` of the base operation, or the enclosing
  operation's `pocket_floor` / caps for internal levels (same rule as the
  polygon planner);
- exact polygon sides: the planner lineage, mapped to the recipe entity IDs.

Curved lateral faces also record `source_domain`: entity, source span index
and the oriented source-parameter subinterval. Offset polygons never appear
as design faces (refused with `curved_skeleton_offset_polygon_exposed`).
Models are accepted by `edge_ops::request::classify_model`: curved bore rims
classify as `C`, polygonal pocket floors as `F`.

## Refusals (typed, model unchanged)

- `curved_skeleton_two_sided_curved_loop_unsupported`: a curved operation
  with material on both sides (blind or partial-height removal, `add`). See
  `docs/blockers/2026-11-30-two-sided-curved-loops.md`.
- `curved_sketch_entities_must_form_one_closed_loop`, degree, weight, knot
  and identity errors from intake.
- `curved_skeleton_boundary_not_certified`, `curved_skeleton_span_budget_exceeded`,
  `curved_skeleton_refinement_budget_exhausted`.
- `curved_skeleton_extent_exceeds_planner_range`,
  `curved_skeleton_value_not_on_planner_grid`.
- Polygon planner refusals are returned unchanged.

## Regularity

This planner currently admits its curved collars only when its family
certificate proves a positive Jacobian. That is a conservative rule of this
construction, not a global CAD requirement. D4 permits declared boundary
singularities when a construction-specific geometric proof establishes shape,
closure, coverage and absence of folds or overlap. Analysis admissibility is
not claimed by this planner.

## Tests

- Rounded plate with a curved through bore, a curved through slot and a
  polygonal blind pocket; concave curved outline with a bore.
- Invariance: rational rotations (3-4-5, 5-12-13, quarter turn), integer
  translations and uniform scaling.
- Seeded corpus of 60 plates with up to three disjoint features (curved bores
  and slots, polygonal through holes and blind pockets) in random poses.
- Oracle: volume of the stored rational maps by 24-point Gauss-Legendre
  quadrature, compared with the analytic section areas (relative 1e-9), plus a
  sampled positive Jacobian; replay audit; tamper detection.
- Near misses: bore crossing the boundary, intersecting bores, interval above
  the stock, curved blind pocket, open loop.
- Edge preflight on a curved model.
