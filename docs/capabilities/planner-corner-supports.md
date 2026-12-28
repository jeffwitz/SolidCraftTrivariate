# Planner corner supports

Kind: Capability. Active specification. Code: `src/sketch_corner_supports.rs`,
selection in `src/sketch_layers.rs` (`graph_with`, `partition_from_graph_with`,
`compact_with_capacity`), proposals in `src/sketch_ring_footprint.rs`.
Decision:
[plan treatment supports first](../decisions/2026-12-05-planner-treatment-supports.md).
Diagnosis and history: [P3 note](../plans/2026-12-05-p3-fold-allocation.md).

## Admitted class

Support selection applies at convex outline corners of non-orthogonal
polygonal sections unless triangulation is forced. The additional compact
proposals require explicit selection for through sections (see below). The ring can
also be tried when no corner requires support.

## Construction

At a convex corner `O` with incident outline edges toward `N` (next) and
`P` (previous): `A = O + f (N - O)`, `B = O + f (P - O)` for the largest
dyadic fraction `f` in `1/2, 7/16, 3/8, 5/16, 1/4, 3/16, 1/8, 3/32, 1/16,
1/32` whose points `A`, `B` and `M = (A + B) / 2` lie on the doubled
planner grid and that passes the admissibility checks below. The planner
reserves this space. Only the supported fallback inserts the construction
segments `A-B` and `O-M`. In the triangulated path each half triangle
becomes three quads, so two cells meet at `O`: the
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

`partition` and `partition_nurbs_aware` keep the same exact check on
**every** projected block control, including the top of a shifted section.
For each incident ray with direction `d = A - O` (or `B - O`), a positive
collinear control relative to `O` with weight `w` must satisfy
`4 dot >= |d|^2 w` (arbitrary precision). No user radius is inferred.
Capacity precedes counts. A zero-support list imposes no extra constraint.

For **initial construction with the compact strategy** of purely subtractive through cuts,
without authored guides or forced partition, try the following before a
global support triangulation:

1. If the incumbent fails capacity, try moving each single free junction
   inside the protected interval to its far endpoint `O + d / 4`. Support
   admissibility excludes other authored vertices in the interval. Do not
   push through a second junction. Reuse connectivity and side provenance;
   require strict positive turns in every quadrilateral, recertify the full
   extrusion and repeat the capacity test (`adjusted_corner_ring`).
2. For two disjoint strictly convex cuts in strictly convex stock, consider
   each pair of whole sides. Walk the two CCW sides **backwards** as opposite
   edges of a strictly convex material quadrilateral. Its interior lies on
   the exterior side of each cut's supporting line. Join the unused chains
   by the two remaining sides to obtain one inner cycle. The cyclic walk
   matches this cycle to the outline, retaining all corners and optionally
   inserting one midpoint per outline edge (`facing_edge_ring`). Both
   contours are consumed exactly once. Positive oriented cells with opposite
   shared traces cancel to the outer contour minus both cuts, so the winding
   multiplicity is one in material and zero elsewhere. The two joins are
   internal construction edges, never design walls. Use the same source
   segment records as the other plans, including operation and entity IDs.
   For this new connection only, require `exact::regular::certify` on
   **every** resulting closed unit span (central block and ring): positive
   determinant and spectral condition number at most `SHARED_MAX_KAPPA`.
   A gap between nearby holes can otherwise save one parent at the expense
   of a nearly flat map. A failed or inconclusive proof discards the bridge,
   not the solid. This does not impose a new condition bound on existing
   partitions, connectivity-preserving slides, or later edge preparation.
3. Compare certified capacity-passing proposals by block count (in NURBS
   optimization mode, assembled parent count first). Sampled conditioning
   breaks ties only. If none pass, retain the previous supported fallback
   and its refusal behaviour. The bounded walk is not a minimality proof.

Select `PlannerStrategy::Compact` or set the existing
`partition_strategy` field to `"compact"` before building. This is
available on both the legacy and the lineage-bearing intake. The
automatic and forced modes keep their previous policies. Auditing a
compact request must reproduce its complete plan, including ownership,
controls and patches. An old plan cannot stand in for that replay.
Existing saved bodies are never repartitioned. No pinned census or
published geometry was replaced. Changing the automatic policy requires
a separate review of the affected support indices.

![Two facing walls, one central cell and six outer cells](figures/facing-ring.svg)

In this example, the facing sides already belong to the cuts. The central
cell adds **two** internal joins. Its perimeter with the two empty triangles
has four unused cut edges and these two joins. Matching the resulting six
edges to the four stock sides with two optional midpoints gives a six-cell
ring. Neither midpoint creates a new design corner. This is a footprint,
not a parent count: assembly can join cells, and explicit edge preparation
can introduce additional parents.

## Refusals and invariance

Intersecting or touching cuts remain invalid. A folded ring, ambiguous slide,
failed capacity check or out-of-budget walk rejects that proposal, not
necessarily the recipe. No new geometric tolerance. Positive bilinear corner
Jacobians suffice on the complete square because the determinant is affine;
extrusion with positive height and common top shift preserves regularity.
Solver admission is deferred.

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

`tests/compact_corner_capacity.rs` checks the original plate, 50 seeded
perturbations and translated, quarter-turned, uniformly scaled copies. An
independent integer oracle checks oriented boundaries, interior traces,
area, height and a closed-span condition bound on these unshifted prisms.
For planar differential `A`, `det A` is positive affine. The corner tests on
`||A||_F² / det A`, `||A||₂ / h` and `h ||A||₂ / det A` extend to the square
by convexity of the numerators. They bound the planar condition and both
possible extremal pairs with the vertical stretch `h`. This is a regression,
not a solver test or a universal condition bound. Additional cases exercise
mixed polygons, a shifted three-hole stock, guide retention, folded-ring
fallback, lineage corruption and native preparation with individual exterior
chamfers and fillets. The thin-plate and shifted convex pair regressions
reject poorly conditioned bridge proposals while keeping a valid solid.
T1 includes the face-ownership, shifted-stock and bridge-quality tests.

## Limits

Reentrant corners are not served; a nearby contour's full-width bridge can
shrink or remove a support; capacity is not yet a guaranteed minimum size.
