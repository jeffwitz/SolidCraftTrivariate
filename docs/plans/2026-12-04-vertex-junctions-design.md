# Vertex junctions on the general path (G3 design note)

Kind: Capability (design note, G3). Base: `origin/main` at `1b1c5f9`.
Status: **awaiting owner validation; no code.** The mission requires this
validation before implementation. The same vertex structure is required
by G2 (see the [G2 note](2026-12-04-top-bottom-edges-design.md), section 3).

## Cases

At a convex or reentrant contour vertex V of the cap, three creases meet:
the vertical edge K and the top edges T1 (on lateral face 1) and T2 (on
lateral face 2). The junctions to qualify are:

- **TT**: T1 and T2 treated, K untreated;
- **TK**: T1 treated and K treated, T2 untreated.

The three-edge blend (all three treated, or a spherical vertex) stays out of
scope.

## Exactness of the junction curve

The treated surfaces are cylinders (fillets) or planes (chamfers) whose
axes or traces are parallel to the creases. Their intersection is the
junction curve that a parameter seam must follow.

| Pair | Intersection | Exact rational representation |
|---|---|---|
| chamfer / chamfer, any setbacks | line | yes |
| fillet / chamfer | plane section of a circular cylinder: ellipse arc | yes (rational quadratic) |
| fillet / fillet, equal radii | axes intersect; the intersection splits into two planar conics in the bisector planes | yes (rational quadratic) |
| fillet / fillet, unequal radii | axes are skew or parallel at different offsets; generically a quartic of genus 1 | no: certified approximation within `APPROX`, or refusal |

The equal-radius case holds for any rational dihedral angle at V and for
TK (one axis vertical, one horizontal, both at distance r from the shared
lateral face). The unequal-radius fillet pair is not rational; the
repository rule (AGENTS.md section 4) then requires a certified
approximation, or a typed refusal (`OffsetNotCertifiable`) in a first lot.

## Candidate structures

Both keep q = 2 on K, T1 and T2 after preparation and keep the parent count
fixed during treatments. The preparation changes the top cells of the
vertical fold at V.

### A. Regular 2×2 corner fold

The vertical fold parent of K gains one axial row above its lateral cells.
Its outer parameter side becomes a 2×2 grid of cells meeting at V: lateral
face 2, lateral face 1, and two halves of the top face separated by a flat
seam. K is the knot line `u = 1` of the lateral row; T2 and T1 are the row
knot for `u < 1` and `u > 1`. The T1 and T2 chains end on interfaces with
this parent.

- Parents: no new parent at V. The T chains are separate parents ending on
  the corner parent.
- Treatments: a TT or TK treatment edits the corner parent and the chain
  parents of the treated edges. The seams are knot lines, not fixed planes:
  their images move with the controls to follow the junction curve of the
  table above. The parent therefore carries two treatments; the
  "treatment neighbourhoods overlap" refusal (`embedded_edge_edit/mod.rs:301`)
  must be replaced by a coupled replay of all treatments on that parent.
- Certificate: a strict positive Jacobian on every closed span is expected
  possible (empty singular set), because no control points coincide. This
  is a hypothesis to prove on the junction spans; it is not established.
- Cost: a fold edit for a non-prismatic parent (profile edit in the lateral
  row, boundary-curve edit in the top row).

### B. Collapsed corner (mitre, owner preference)

The T1 and T2 folds end on their mitre surface at V. The corner cell where
K, T1 and T2 meet has coincident controls at V (an order-one singular point)
or along the mitre seam (a singular segment). No face is entirely singular.

- Parents: one corner parent per prepared vertex, or the corner cell kept in
  the vertical fold parent as its top row with a collapsed edge.
- Treatments: the mitre is a fixed parameter boundary. The T fold ends are
  oblique planar cuts only for chamfer/chamfer and for equal-radius fillets
  in the bisector plane; otherwise the end surface is not planar and the
  mitre interface must be updated on both sides.
- Certificate: the strict closed-span Jacobian certificate fails at the
  collapse by construction. Validity uses the D4 route already used by the
  floor termination: positive interior orientation by exact Bernstein sign,
  declared boundary singular strata with their parameter equations, exact
  interfaces and a coverage argument.

## Comparison

| Criterion | A. Regular corner fold | B. Collapsed mitre |
|---|---|---|
| Parents added at preparation | none at V (one extra axial row in the K parent) | up to one per vertex |
| Parents changed by a TT/TK treatment | corner parent and the treated chains | corner cell and the treated chains |
| Singular set | empty (to be proved) | point or segment at V, declared |
| Certificate | strict span Jacobian | orientation sign + singular strata + coverage |
| Exactness | as in the table; seams follow the curve | as in the table; the mitre interface is fixed at preparation |
| Volume reference | PR #30–#32 rectangular perimeter | same |

## Acceptance criterion (from the mission)

The complete top contour of a rectangular box treated through the general
path gives the same volume as PR #30–#32, with no entirely singular face,
and the same operation passes on a polygonal contour of the G1 corpus.

## Decision requested

1. Structure A or B (or another) for the vertex at a prepared vertical fold.
2. Whether unequal-radius fillet pairs are refused in the first lot or built
   as certified approximations.
3. Whether the existing vertical-edge treatment may become a coupled edit of
   the corner parent at V (A), which changes the admitted vertical class:
   today it edits only its two-cell prism fold.
