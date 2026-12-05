# Planner corner supports

Kind: Capability. Active specification. Code: `src/sketch_corner_supports.rs`,
selection in `src/sketch_layers.rs` (`graph_with`, `partition_from_graph_with`,
`with_corner_capacity`). Decision:
[plan treatment supports first](../decisions/2026-12-05-planner-treatment-supports.md).
Diagnosis and history: [P3 note](../plans/2026-12-05-p3-fold-allocation.md).

## Admitted class

Convex corners of the outer contour of a `sketch_layers` section that is
neither purely orthogonal nor forced to triangulation.

## Construction

At a convex corner `O` with incident outline edges toward `N` (next) and
`P` (previous): `A = O + f (N - O)`, `B = O + f (P - O)` for the largest
dyadic fraction `f` in `1/2, 7/16, 3/8, 5/16, 1/4, 3/16, 1/8, 3/32, 1/16,
1/32` whose points `A`, `B` and `M = (A + B) / 2` lie on the doubled
planner grid and that passes the admissibility checks below. The planner
adds the construction segments `A-B` and `O-M`. In the triangulated path
each half triangle becomes three quads, so two cells meet at `O`: the
prepared fold is inherited, with rails `|OA| / 2` and `|OB| / 2`.

Corners are served from the most acute. In the supported path, a contour
receives its automatic mid-level bridge only if no chosen bridge crosses its
vertical extent.

## Admissibility (exact, doubled integer grid)

- `M` and the centroid inside the outline and outside every cut contour;
- no contour segment touches the triangle except the two incident edges,
  which only carry `O-A` and `O-B`; no contour vertex in the triangle;
- no automatic bridge crosses the interior except along `O-M`;
- explicit guides do not cross it;
- disjoint from the supports already accepted.

## Selection (capacity)

`with_corner_capacity`, called by `partition` and `partition_nurbs_aware`:
if the selected candidate has a junction on an incident edge closer to `O`
than `|OA| / 4`, the supported triangulated candidate replaces it when it is
admissible itself; otherwise the selected candidate is kept. The test is
linear and exact (`4 dot >= |d|^2 w`, arbitrary precision).

## Refusals and invariance

No support at a corner: the planner keeps its previous behaviour there.
Scale invariance holds when every candidate fraction is representable on
the grid (recipes in 1/32 mm units). The fold, its certificate and every
treatment are certified downstream as before.

## Tests

Unit tests in `sketch_corner_supports` (hexagon supports clear of holes,
scaling 32 to 64, quarter turn, orthogonal and forced cases, nearby hole,
exact capacity with weight 2^60); public regression
`acute_vertices_accept_usual_sizes_through_the_public_entry`; full
generality sweep (`tests/edge_generality_sweep.rs`).

## Limits

Reentrant corners are not served; a nearby contour's full-width bridge can
shrink or remove a support; capacity is not yet a guaranteed minimum size.
