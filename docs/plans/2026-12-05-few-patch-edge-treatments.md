# Vertical edge treatments on few-patch parents (decision needed)

Kind: Capability (planning). Phase 3 of
[few-patch sections](2026-12-05-few-patch-sections.md).

## Why the current fold path does not apply

The prepared edge path (`embedded_edge_prepare` + `nurbs_fold_edit`) edits
a dedicated *fold parent* with a canonical layout (two spans, crease at
knot 1, exact bilinear planar translation prisms). Few-patch parents are
rational Coons maps with many C0 spans; they have no such fold parents.
Declaring `embedded_edges` on them is only useful together with an edit
operator that works on them.

## Where a design vertical edge lies in a few-patch body

1. Inside a patch side, at a C0 knot (a crease inside one parent): the
   common case for hole corners and many outline corners.
2. At a patch corner: two sides of one parent meet there (for example the
   four corners of a plain rectangle, one patch).
3. At the end of a cut: two parents meet there.

A fillet makes the boundary smooth at its contacts. A tensor patch corner
on a smooth boundary has a zero Jacobian (angle pi), so after a fillet the
treated edge must lie inside a patch side, never at a patch corner.

## Options

A. Local parent edit (generalized fold edit): insert knots at the contact
   parameters along the side, replace the boundary row by the exact
   profile and adjust the inner rows; certify. Parent identities are kept.
   Case 1 is direct; cases 2 and 3 need the patch layout changed around
   the corner first (a new cut, or a corner moved), which is a local
   re-plan anyway.

B. Section operation and re-plan: the treatment replaces the corner of the
   section contour by the exact profile (arc or segment) and the section is
   re-planned with the same rules (the planner already refuses smooth
   points as patch corners and adds cuts where a face lacks corners).
   History is the list of contour treatments, keyed by design identities
   (operation, role, sketch entity), as the cap through-cut already does.
   One construction for all three cases; parents are rebuilt at each edit
   (stable identities only while the plan topology is unchanged).

Owner decision (2026-12-05): B first, then A. Recommendation was: B first (uniform, exact, reuses the planner and the
history replay of `cut_through_cap`), then A as an optimization for case 1
when parent identity persistence matters (owner decision D6).
