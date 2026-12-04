# Straight top and bottom edges on the general path (G2 design note)

Kind: Capability (design note, G2). Base: `origin/main` at `1b1c5f9`.
Status: **blocked at the corner cell**; see
[the blocker](../blockers/2026-12-04-top-edge-corner-cell.md). The section
template and chain coherence below are ready for implementation once the
owner chooses the vertex structure.

## Class

A straight crease between a planar cap (`cap_start` or `cap_end`) and a
planar lateral face (`lateral`, `through_wall` or `pocket_wall`), orthogonal
to the extrusion: census class `C`, `straight`. In the G1 corpus every such
edge has q = 1 (one owner cell per segment).

## 1. Section template in a cell of the cap layer

A cap-layer cell of the planner is an exact bilinear planar translation
prism (`embedded_edge_prepare/prism.rs:80`): a horizontal convex quad
`[R0, R1, R2, R3]` and a vertical translation `d`. Let the edge be the side
`R0 R1` at the top. In the vertical section perpendicular to the edge, the
reference template of the mission applies: E on the edge, P on the cap,
I inside, Q on the lateral face, with A, B, Y, Z, Z' as in
`embedded_edge_templates::prepare_t1` (`src/embedded_edge_templates.rs:133`),
which is exactly that five-cell template. No new planar template is needed.

The section points must not be dimensionless fractions of the cell
(`PreparationPolicy::single_corner_alpha` scales with the local quad).
`nurbs_fold_edit` requires a fold whose layers are translations along one
normal, perpendicular to the section (`nurbs_fold_edit/geometry.rs:126`).
The cap-layer quads of a chain are not parallelograms along the edge, so
fractions would give a section that varies along the edge. The template
therefore places A, B, Y, Z, Z' at **absolute distances** from the edge,
common to the whole chain: `a` along the cap normal to the edge, `b` down
the lateral face, inner points at `(a', b')` with `a' < a`, `b' < b`.
They are chosen from the minimum, over the chain, of the cap-layer depth
and the inner distance from the edge to the opposite cell boundaries, with
the same dimensionless policy fractions (1/3, 2/3) applied to that minimum.
F1 and F2 are then straight prisms along the edge; G1, G2 and G3 are
trilinear cells between the two end sections and absorb the
non-parallelogram shape. Each G cell is certified like any prepared cell
(`embedded_edge_prepare/parents.rs:197`, strict span certificate).

A single-layer body carries the top and the bottom edge of the same side
in one cell. The bottom edge lies on corner Q of G2 = [Z', I, Q, B]. The
second edge is prepared by `prepare_t1` on G2 at that corner, as in the
sequential planar reference (182/182 in both vertex orders,
`docs/capabilities/embedded-edge-preparation.md`).

## 2. Coherence along a chain

The planner's internal boundaries meet a contour side at arbitrary angles.
`nurbs_fold_edit` accepts only fold layers bounded by planes perpendicular
to the edge (same check, `geometry.rs:126`). Two compatible routes:

- **Perpendicular junctions.** Inside the strip of width `a` along the
  edge, move the internal junction where a planner boundary meets the edge
  so that the strip is crossed perpendicularly, as the collar already moves
  internal junctions to dyadic parameters (`embedded_edge_templates/collar.rs:118-168`). The
  material boundary is unchanged because the moved point stays on the
  straight design edge.
- **Oblique fold layers.** Generalize `nurbs_fold_edit` from translation
  prisms to *ruled folds*: every `(u, v)` control row is a straight line
  parallel to the edge, and each layer boundary is a planar cut of the
  cylinder over one perpendicular profile. A planar oblique cut of a
  cylinder is an affine image (a shear along the edge) of the perpendicular
  section, so the conic or chord profile stays exact and the shear acts
  exactly on homogeneous controls. The independent volume oracle becomes
  area times axial length at the section centroid (Cavalieri).

The second route also serves oblique end faces (polygon corners that are
not right angles) and keeps the planner partition intact; it is the
preferred route. Either way the fold of a chain is one parent per run of
cells, fused as in `embedded_edge_prepare/parents.rs:68`.

## 3. The corner cell: an obstruction

The mission admits, for G2, only top edges whose two ends are untreated
lateral faces. Every end of a straight top edge of a polygonal contour,
outer or hole, is a contour vertex V carrying a vertical design edge.
Preparation folds **every** vertical edge (`prism.rs:133`), and its fold
parent spans the whole height, including the top layer
(`embedded_edge_prepare/axial.rs`).

**Lemma.** Let T be a top edge ending at the vertex V, let K be the vertical
edge at V, and let `R_T(r)`, `R_K(r)` be the material removed by a fillet or
chamfer of size `r` on T (ends on untreated faces) and on K. For every
`r > 0`, `R_T(r) ∩ R_K(r)` is nonempty: it contains every material point
close enough to V. A parent that meets this intersection is modified both
by a treatment of T and by a treatment of K.

Consequences under the G2 rejection criteria ("a parent outside the treated
fold is modified" rejects the lot) and the existing admission of vertical
edges:

1. The fold of T and the fold of K must share at least one parent at V.
2. The current vertical fold parent (two cells, straight prism over the full
   height, `geometry.rs:63-126`) cannot be that shared parent: the top
   edge on its outer side is a parameter-cube edge of that parent with
   q = 1, which G2 forbids.
3. Hence G2 cannot be implemented without changing the prepared structure
   of every vertical fold at every contour vertex where a top edge is
   prepared, which is a vertex template. The mission reserves vertex
   templates for G3 and requires the owner's validation of their design
   before code.

The restriction "untreated ends" removes the junction *geometry* (two
treated profiles meeting) but not the shared-parent *topology*. This is
the stop condition of AGENTS.md section 7: the general construction needs
an owner decision.

## 4. Candidate vertex structures

Both candidates keep q = 2 on the three edges at V and add no parent: they
reorganize, during preparation, the top cells of the vertical fold.

**A. Regular 2×2 corner fold.** The vertical fold parent of K gets one more
axial row whose outer side folds over the top edges: its outer parameter
side is a 2×2 cell grid meeting at V, mapped to lateral face 1, lateral
face 2 and two halves of the top face separated by the flat mitre seam.
The three creases are interior knot lines of that side: K at `u = 1` in the
lateral row, T1 and T2 at the row knot for `u > 1` and `u < 1`. No control
points coincide; the singular set stays empty. The chains of T1 and T2 end
on interfaces with this parent. A treatment of K edits the whole parent; a
treatment of T1 edits its chain and the corner row of the K parent. This
needs a fold edit for a non-prismatic parent (profile edit in the lateral
row, boundary-curve edit of the top row) and a coupled transaction like the
floor termination (`embedded_edge_edit/floor_termination.rs`).

**B. Collapsed corner (mitre).** The same three folds meet in a corner cell
whose controls at V are coincident (an order-one singular point, or a
singular segment along the mitre seam), as the owner prefers for mitres.
The prepared shape of the vertical fold below the corner row is unchanged,
so vertical treatments that stay below the corner row are unaffected. The
singular locus must be declared and certified; no face is entirely
singular.

Both need, for any top-edge treatment, the ruled fold of section 2 and an
edit of the corner parent. The comparison by parent count, exactness and
certificate belongs to the G3 note
([vertex junctions](2026-12-04-vertex-junctions-design.md)), because the
same vertex structure carries the treated-treated junctions.

## 5. What is not blocked

- Section template reuse and absolute offsets (section 1).
- The ruled-fold generalization of `nurbs_fold_edit` (section 2), which also
  admits oblique ends; it is independent of the vertex choice.
- The G1 sweep, which already enumerates the class and records its refusal
  (`LineageUnavailable` on prepared operands, `embedded_edge_edit/mod.rs:229`).
