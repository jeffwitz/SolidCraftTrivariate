# Capability: regular planar sections for stations

`regular_section(&Json)` is opt-in. Accept a `sketch_layers_v2` outer loop
and zero or more disjoint strictly internal through removals; the height is
not a section dimension. No pockets, additions, touching, self-intersection
or nesting. Polygonal edges and positive rational spans must pass the
curved-skeleton simplicity and nesting proof. Return an immutable section
with an exact **unit-height witness** for its planar maps and incidence;
not a claim about the conditioning of a unit extrusion. Existing builders
and D4 are not alternatives on refusal.

## Construction and geometric validity

Use ring cuts to propose an arrangement, not to certify it. Work with exact
incoming/outgoing directions. Smooth nodes are side knots, never tensor
corners. Try four genuine corners, or locally connect side midpoints to an
interior candidate in an n-quad fan. Each side must have certified speed
ratio at most four. Partial matching splits the interface domain only,
not its neighbour's control net. All arithmetic after candidate selection
is rational on quantized inputs. No approximation allowance.

Account for every original half-edge with material on its left, both
directions of each cut, and each radial pair exactly once. Native structure
checks complete side coverage, exact traces and opposite orientation.
Interior oriented boundaries therefore cancel. For any regular value off
the traces, the sum of cell winding numbers is the winding of the simple
outline minus the holes (one or zero). Every preimage contributes +1 by
the closed-span certificate. This proves single coverage, not just equality
of areas. Regular joins have opposite interior sides; the same result
extends by closure, with identified boundary points. No sampling verdict.

## Regularity and refusal

For the planar columns of `N = W² J`, the ratio `||N||²_F / det N` is
`κ₂ + 1/κ₂`. Bound that ratio by exact Bernstein enclosures of the original
unit-span derivatives. Positive determinant mandatory on **closed** spans.
Return quality separately if the cap `SHARED_MAX_KAPPA` cannot be proved;
never qualify such a case or infer mechanical admissibility (deferred).
Refuse incomplete orientation, invalid traces, unproved speed, or storage
overflow. A failed operation does not mutate its input.

Tests: `cargo test --profile iter --locked --offline --test regular_sections`.
Include 50 seeded profiles, similarity copies, local split and near misses.
The [campaign protocol](../plans/2026-12-22-general-sweeps.md) is separate.

## Closed rims without a corner

A fully smooth circuit has no genuine tensor corners. On a material disk
with three to sixteen spans after the exact simplicity refinement, contract each endpoint halfway toward
the arithmetic mean of those endpoints. Retain each refined arc as one
side of a regular four-sided chart with two straight spokes and a reversed
inner chord. Fill the chord loop with one chart for four chords, otherwise
use the regular midpoint fan. The seam is not a new vertex of the design.
Do not treat the rim itself as a four-corner face or collapse a pole.

Each spoke, chord and fan ray has its own pair of opposite half-edges.
Exact clocks, paired intervals, strict closed-span planar maps, winding,
condition status and the storage checks above still apply. The candidate
centre need not work for every curve. If it does not, refuse rather than
sampling the rim or weakening the regularity check. One and two genuine
corners remain outside this construction. No analysis admission.

`tests/regressions/smooth_section.rs` covers the nonuniform closed rational
source previously rejected at the corner count, generated ellipses with
transformed copies, a broken seam, source IDs, area and first moments,
station replay and STEP. A four-span source may arrive as eight half-spans:
the test compares the exact oriented union of intervals per authored knot
span, not the number of wall pieces. Set `STATION_OCCT` and `STATION_OUT` for readback.

## Concave spans on a disk

A change in curvature and a reentrant vertex are different predicates.
For example, prolonging the opposite end tangent of a quarter arc can
duplicate the adjacent straight edge. The proposed cut then has no
second material side. Never discard an unmatched half-edge to fix this.

If every ring arrangement failed on one certified simple curved loop,
also propose the intact loop without cuts. There are no holes to open.
Use the same oriented coverage check, chart budget, exact side clocks,
closed-span determinant and native interface checks. P1 still grades the
physical-height extrusion separately. No new tolerance, new family,
change to previously successful layouts or analysis admission. Refuse
a returning tangent, an invalid loop or an unproved chart.

Run `cargo test --profile iter --locked --offline --test concave_boundary`.
The supplied corner and 50 seeded cuts include a rotated, scaled and
translated copy. The 22 pairs in `tests/regressions/concave_cells.jsonl`
store the controls from the reviewer's generic_crossing.py (seed 24122216)
and the stock, pad and tool dimensions in millimetres. Check both cells
and their transformed copies against analytic circular-segment volumes
and material membership. These are development geometries. Their separate
certificates do not certify an assembled part.
