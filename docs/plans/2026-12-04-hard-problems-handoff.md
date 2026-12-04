# Hard problems of the general edge path (hand-off)

Kind: Capability (planning). Base: `claude/edge-generality-sweep`.
Purpose: isolate the problems that need mathematical design, separated from
routine engineering, for a dedicated agent. Ordered by expected value.

## P1. Vertex structure shared by three folds (blocks G2 and G3)

**Question.** At a contour vertex V where the vertical crease K and the cap
creases T1, T2 meet, find a preparation of the cells near V such that:
q = 2 on K, T1, T2; no parent is added by a treatment; a treatment of any
one of K, T1, T2 (ends untreated) edits only a declared parent set; the
TT and TK junctions of the
[G3 table](2026-12-04-vertex-junctions-design.md) are exact; no face is
entirely singular. It must hold for any rational dihedral angle, for convex
vertices (outer contour) and for saddle vertices (hole corner: reentrant K,
convex T).

**Why it is hard.** The lemma of the
[G2 note](2026-12-04-top-bottom-edges-design.md), section 3, forces a parent
shared by the folds of K and T. The current vertical fold is a two-cell
translation prism over the full height (`src/nurbs_fold_edit/geometry.rs:63-126`)
and cannot be that parent. Both candidates (A regular 2×2 corner fold,
B collapsed mitre) need an existence proof: a trilinear or low-degree
corner map with a strict (A) or declared-singular (B) Jacobian certificate,
before and after each admissible edit.

**Deliverables before code.** A short proof or counterexample for A on a
right-angle convex vertex, then a general angle, then a saddle vertex; the
edit of the corner parent for a treatment of K and of T1 as explicit control
updates; the certificate route. The owner must choose A or B and approve
coupled edits of a shared parent (replacing the overlap refusal at
`src/embedded_edge_edit/mod.rs:301`).

**Where code would go.** Vertex template in `src/embedded_edge_prepare/`
(planner and axial copies), corner-parent edit in `src/nurbs_fold_edit/`,
coupled transaction in `src/embedded_edge_edit/` on the model of
`floor_termination.rs`.

**Acceptance.** The mission's G3 criterion: complete top contour of a box
equals the PR #30-#32 volume with no singular face, and the same operation
passes on a polygonal contour of the G1 corpus.

## P2. Fans with a nearly flat corner cell

**Question.** Four of 24 corpus bodies (gen13, gen14, gen16, gen19) still
refuse preparation with `Template(BudgetExceeded)`. In each, a planner cell
incident to a reentrant sharp vertex has an angle near 180° there, and its
outer edge passes close to the vertex. No collar that keeps the outer edges
fixed exists (argument in
[the collar blocker](../blockers/2026-12-04-collar-wide-reentrant-fans.md)).

**Fixtures.** Unit test
`embedded_edge_templates::collar::wide_reentrant_fan_tests::nearly_flat_corner_cell_refuses`;
bodies `corpus::spec(case, SEED)` for those cases in
`tests/edge_generality_sweep.rs`.

**Two directions; decide which is general.**

- Planner side: the quads come from `src/sketch_quads.rs`
  (`quadrangulate`, triangle split by centroid and edge midpoints). An
  obtuse triangle at a reentrant vertex gives the flat quad corner.
  Characterize and enforce a minimum angle margin for cells incident to a
  sharp vertex, with a proof that the collar then always exists.
- Template side: a coordinated two-cell template that also splits the
  neighbour across the near edge, with conformity of that neighbour's other
  interfaces.

## P3. Absolute fold allocation

**Question.** The fold size is a fraction of the local cell
(`PreparationPolicy`, `src/embedded_edge_prepare/mod.rs:27`). The admissible
treatment size then depends on the planner's partition: on gen07, a
reentrant edge of a 12 mm hole refuses fillets of 1/4 mm. Cap edges require
absolute offsets common to a chain anyway (G2 note, section 1). Define an
allocation from geometric clearance (distance to other features and to
adjacent creases) with a monotone, provable size bound. This changes an
owner decision ("placement is an explicit dimensionless policy").

## Not for the dedicated agent (routine)

- Ruled-fold generalization of `nurbs_fold_edit` (oblique planar layers as
  a shear of the perpendicular profile, G2 note, section 2): exact and
  well-posed, engineering effort only.
- Pre-existing failure of
  `embedded_edge_preparation::all_thirty_named_sources_prepare_without_refusals`
  on `main`: `77e99f9` added `floor_basis` support preparation after the
  test (`45673c7`); decide whether the test's "unaffected parent" set must
  include pocket supports, then fix one side.
- Owner decision on the collar contract test
  `an_unrepresented_dividing_ray_is_not_silently_admitted`.
- Complete T3 run of `edge_generality_sweep_full`.
