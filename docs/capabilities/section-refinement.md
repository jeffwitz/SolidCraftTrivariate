# Dyadic tensor quality for a regular section (P1)

**Capability, opt-in.** `section_patches::quality::refined_section` applies
only to a strict [regular section](regular-sections.md) with isolated
through removals or no holes, at **recipe height**. The first L1 arrangement
is not optimized here. Each named parent must be an orthogonal extrusion
of a positive-weight polynomial or rational patch, linear in height with
one initial axial interval. A corner is tested using its actual one-sided
tangents; a smooth seam gets no angle allowance. P3 and D8 still require
polygons. Never retry a failed search through P1. No new recipe, default, feature, solver
admission, edit of a saved body or guarantee of treatment readiness.
`RegularSection` alone still says nothing about the height-dependent bound.

## Proof and optimization

For each original bilinear span use all four corners. With oriented planar
determinant d and dot product p, store `max |p|/d`. The angular cap k is
exactly `2k |p| <= (k² - 1) d` for d positive. This floor is unchanged by
independent positive derivative scaling. It is not improved by adding knots.
The [common proof](section-census.md#closed-domain-test-no-numeric-tolerance)
extends the corners to the full span. In Rust, compare the scaled planar
Gram matrix G to `h² I` using positive semidefiniteness of `k² G - h² I`
and `k² h² I - G`, **and** check planar `k trace(G) <= (k²+1) d` on the
same scaled map. Denominators cancel. No floating classification, epsilon,
quadrature or assumption that all curved maps attain extrema at corners.

For a rational span form `N = W² J_xy`. Express both squared column
lengths, their **signed** dot product, `det N` and `W⁴` in a common
Bernstein basis of bidegree `(4p,4q)`. Use the same inequalities on every
coefficient tuple, with `h² W⁴` for the axial term. This is sufficient,
not necessary: the two matrix cones and the scalar half spaces are convex.
The angular ceiling uses the largest coefficient ratio `|dot| / det`.
Restrict all five fields together to establish positivity of the oriented
area and definiteness of the Gram coefficients if needed (depth 12, 256
splits per span). Skip a direction only if every polynomial is constant
in it. These are proof subdivisions, not inserted knots. An exhausted
proof or rejected grid is not a measured violation. Keep the four-corner
proof for bilinear equal-weight spans.

Try 1, 2, 4, 8, 16 equal intervals per original knot interval in u and v,
and one common axial count from the same set. For fixed height enumerate
assignments of the shorter axis of each parent. Intersect all masks of
compatible counts on each crossing interval of the other axis. The least
remaining counts minimize the cost for that assignment. Prune only when
current minimum sums cannot beat the first best. Sum costs
`(sum u)(sum v) z` across parents. Tie order is smaller z then depth-first
ascending counts, u first for square grids. A search cap per parent and
height returns an explicit failure, not an optimality claim. This is a
minimum over these counts for this **one** arrangement, not a minimum
over knot locations, charts, alternate partitions or all storable bodies.
For curves the minimum is over grids accepted by this sufficient certificate.

Insert real knots in the original parents. Neighboring parents do not inherit
lateral splits. Re-extract the actual stored spans, prove the volume bound
again, and require the exact native interface and structure audits and the
predicted count. Physical walls, orientation and lineage come from the L1
proof and exact restriction. For the polygonal census the [independent checker](../../scripts/experiments/section_census/refinement.py)
verifies tensor interpolation, identifiers, full metadata, ordered incidence,
area, moments and condition from the two reopened nets.

## Decisions and diagnostics

Always require closed-span volume κ₂ ≤ `SHARED_MAX_KAPPA` (50). A: no
refinement and angular ceiling ≤10; B: total factor ≤4 and angular ceiling
≤20; C: factor ≤16 with warning, never a fallback for an incomplete proof.
For a span incident to an acute **material** corner δ alone, the angular
band may be raised to cot(δ/2), not the hard cap. Compare exact cotangents;
never credit a convex hole tip, free junction or subdivision. Report the raw
bound regardless. Return initial and final counts, common height count,
per-interval factors, most expensive named parent and cost, both condition
ceilings, attributed corners and the parent/span responsible for an angular
warning. A cost warning follows from the reported counts. Refuse atomically
on L1 failure, an unsupported map, a proved angular violation, search budget,
no feasible dyadic grid, a minimum beyond budget, storage failure or failed
native audit. A refusal is not evidence that the CAD solid is impossible.

Controls: `cargo test --profile iter --locked --offline --test section_refinement`
includes 50 seeded admitted boxes and transformed copies, exact equality,
a thin rhombus, design attribution, a displaced circular cut formerly
refused solely by the polygon guard, 50 seeded ellipses and transformed
copies, full-height 16-layer successes and blocked grids, contacts, blind
inputs and cost refusals. Check moments, material and native walls; set
`STATION_OCCT` and `STATION_OUT` for independent STEP reads. The exact
unit tests (`--lib -- section_bound::prism tensor_subdivision::integer_checks`)
include nonuniform weights, a hidden slow interval and a large interior
shear with identity derivatives at every corner. For the exposed diagnostic only, build the
`section_census` example and run `python3 scripts/experiments/section_census/refinement.py BASELINE/L1 FRESH --adapter target/iter/examples/section_census`
with the [P0 baseline](../reviews/2026-12-23-section-census/README.md).
