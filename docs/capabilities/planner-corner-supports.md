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
The scaling condition is unchanged representability of every fractional
candidate on the doubled planner grid before and after scaling, not just
of the selected candidate. The regression compares coordinates scaled by
32 and 64. Coarser grids can select different fractions. The quarter-turn
regression checks that both acute corners keep a support; it does not
establish unchanged capacity under rotation. The fold, its certificate and
every treatment are certified downstream as before.

## Tests

Unit tests in `sketch_corner_supports` cover hexagon supports clear of holes,
orthogonal and forced cases, a nearby hole and exact capacity with weight
2^60. `supports_follow_uniform_scaling_on_representable_grid` compares
scales 32 and 64; `acute_corners_keep_supports_after_a_quarter_turn` checks
support existence.

In `tests/edge_generality_sweep.rs`,
`acute_outline_vertices_keep_nontrivial_prepared_rails` checks the prepared
rail lengths. `acute_vertices_accept_usual_sizes_through_the_public_entry`
checks the four operations at 1/2, 1 and 2 mm on both acute gen20 vertices,
with unchanged parent identities; replacement equality and exact replay
are checked on the first vertex at 2 mm. The full generality sweep retains
its separate coverage. Results are tied to revisions in the
[validation record](../plans/2026-12-04-hard-problems-handoff.md#6-validation-record).

## Limits

Reentrant corners are not served; a nearby contour's full-width bridge can
shrink or remove a support; capacity is not yet a guaranteed minimum size.
