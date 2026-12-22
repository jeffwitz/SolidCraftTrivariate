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
