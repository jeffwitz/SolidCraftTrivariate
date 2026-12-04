# Straight top and bottom edges on the general path (G2 design note)

Kind: Capability (design note, G2). Base: `origin/main` at `1b1c5f9`.
Status: **blocked at the vertex** until the owner decides the vertex
structure and coupled reconstruction (see the
[blocker](../blockers/2026-12-04-top-edge-corner-cell.md) and the
[G3 note](2026-12-04-vertex-junctions-design.md)). Sections 1 and 2 can be
implemented independently of that decision. Revised after the
[external audit](../reviews/2026-12-04-generality-audit/README.md).
Resumption entry point: [resumption guide](2026-12-04-hard-problems-handoff.md).

## Class

A straight crease between a planar cap (`cap_start` or `cap_end`) and a
planar lateral face (`lateral`, `through_wall` or `pocket_wall`), orthogonal
to the extrusion: census class `C`, `straight`. In the G1 corpus every such
edge has q = 1 before preparation (one owner cell per segment).

## 1. Section template in a cell of the cap layer

A cap-layer cell of the planner is an exact bilinear planar translation
prism (`src/embedded_edge_prepare/prism.rs:80`): a horizontal convex quad
`[R0, R1, R2, R3]` and a vertical translation `d`. Let the edge be the side
`R0 R1` at the top. In the vertical section perpendicular to the edge, the
reference template of the mission applies: E on the edge, P on the cap,
I inside, Q on the lateral face, with A, B, Y, Z, Z' as in
`embedded_edge_templates::prepare_t1` (`src/embedded_edge_templates.rs:133`),
which is exactly that five-cell template. No new planar template is needed.

The section points are placed at **distances common to the whole chain**,
not at fractions of each cell (`PreparationPolicy::single_corner_alpha`
scales with the local quad, which varies along the chain): `a` along the
cap normal to the edge, `b` down the lateral face, inner points at
`(a', b')` with `a' < a`, `b' < b`. This stays a dimensionless policy:
`a = η · d_chain`, where `d_chain` is a certified clearance of the chain
(the minimum over its cells of the cap-layer depth and of the inner
distance to the opposite cell boundaries) and `η` a dimensionless factor
(see the resumption guide, P3). F1 and F2 are then straight prisms along
the edge; G1, G2 and G3 are trilinear cells between the two end sections
and absorb the non-parallelogram shape. Each G cell is certified like any
prepared cell (`src/embedded_edge_prepare/parents.rs:197`).

A single-layer body carries the top and the bottom edge of the same side in
one cell. The bottom edge lies on corner Q of G2 = [Z', I, Q, B]; it is
prepared by `prepare_t1` on G2 at that corner, as in the sequential planar
reference (182/182 in both vertex orders,
`docs/capabilities/embedded-edge-preparation.md`).

## 2. Fold layers with oblique planar ends

The planner's internal boundaries meet a contour side at arbitrary angles,
and polygon corners are not right angles. `nurbs_fold_edit` accepts only
fold layers bounded by planes perpendicular to the edge
(`src/nurbs_fold_edit/geometry.rs:126`). Generalize it to:

```
F(X, w) = X + [(1 − w) t0(X) + w t1(X)] d,
```

where `X(u, v)` is the perpendicular section, `d` the unit edge direction
and `t0`, `t1` affine functions of the section point giving the two planar
ends. The Jacobian is proportional to `J_section · (t1 − t0)`, so the
condition to certify is `t1 − t0 > 0` on the section (a strictly positive
height), together with the existing section checks. Each end plane is its
own affine map of the section; two non-parallel end planes are not one
global shear. The conic or chord profile stays exact because every end is
an affine image of the perpendicular profile, and affine maps act exactly
on homogeneous controls. The independent volume oracle integrates the
height `t1 − t0` over the section.

The alternative (moving the chain's internal junctions so that the strip is
crossed perpendicularly) does not handle oblique corners; it is not
retained.

## 3. The vertex: why G2 needs the vertex structure

Every end of a straight top edge of a polygonal contour, outer or hole, is
a contour vertex V carrying a vertical design edge K. Preparation folds
every vertical edge (`src/embedded_edge_prepare/prism.rs:133`) over the
whole height (`src/embedded_edge_prepare/axial.rs`).

**Lemma (convex vertex only).** Let V be a convex vertex, T a cap edge
ending at V, and `R_T(r)`, `R_K(r)` the material removed by a treatment of
size `r > 0` of T (ends on untreated faces) and of the vertical edge K,
each compared with the same initial material M. Both sets lie in M and
contain every point of M close enough to V, so `R_T(r) ∩ R_K(r)` has
nonempty interior. A parent meeting it is changed both by a treatment of T
and by a treatment of K.

**Reentrant vertex: the overlap argument does not apply.** There K is
reentrant: its fillet or chamfer adds material in the complement of M,
while the treatment of T removes material inside M. Compared with the same
M, the two changed sets have disjoint interiors. (The first version of this
note stated the lemma for every vertex; the external review of 2026-12-04
pointed out this error.) A coupling may still be needed, but through the
boundary rather than the volume: the material added by K attaches to the
lateral face that carries the fold of T near V and shortens the edge T.
Whether this forces a parent shared with K's fold depends on how the added
material and the lateral interface are represented; it is **not proved**.

Consequences at a convex vertex, with the G2 criterion "no parent outside
the treated fold is modified" and vertical edges remaining admitted:

1. the folds of T and K share a parent at V;
2. the current vertical fold parent (two-cell straight prism,
   `src/nurbs_fold_edit/geometry.rs:63-126`) cannot be it, because T would
   have q = 1 on it;
3. G2 therefore needs the vertex structure of G3, even with untreated ends,
   and a coupled reconstruction of the shared parent.

At a reentrant vertex the same conclusion must be established from the
interfaces and the representation before it is used for a construction.

The regular 2×2 corner map of the G3 note (structure A) provides a prepared
shared parent with q = 2 on K, T1 and T2 and no singularity. What remains
open for G2 is listed in the G3 note under structure A: fitting it to the
neighbourhood and the explicit edits for a treatment of T alone and of K
alone.

## 4. Work items, in order

| Item | Depends on | Location |
|---|---|---|
| Chain section template with common distances (section 1) | P3 allocation rule | `src/embedded_edge_prepare/` |
| Oblique-end fold layers (section 2) | none | `src/nurbs_fold_edit/` |
| Corner parent fit and edits for T alone, K alone | owner decision A/B | `src/embedded_edge_prepare/`, `src/nurbs_fold_edit/` |
| Coupled reconstruction of shared parents | owner approval | `src/embedded_edge_edit/` |
| G1 sweep class `cap/straight/*` declared admitted | all above | `tests/edge_generality_sweep.rs` |

Today the class is refused on prepared operands with `LineageUnavailable`
(`src/embedded_edge_edit/mod.rs:229`), as recorded by the G1 sweep.
