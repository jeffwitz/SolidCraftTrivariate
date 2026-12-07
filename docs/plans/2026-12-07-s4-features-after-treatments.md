# S4: features after treatments (specification)

Kind: Capability (plan). Status: specification for the owner, revised
2026-12-07 after the S3 qualification; no S4 code before S3 is merged.
First milestone: **a through hole cut after an existing native fillet,
without losing it.**

## Goal

Edge treatments need not come last. After a native fillet or chamfer, the
designer can add a through hole (then a blind hole, a fill, a boss, a new
extrusion from a design face), treat again, save, reopen and edit an earlier
operation, without losing the earlier treatments. S4 changes the topology of
the stored body **locally**: parents away from the new feature keep their
data byte-identical. No general 3D Boolean engine.

## Reference scenario (first witness)

1. A plate with a spline hole (sketch 1), extruded natively (ring planner).
2. A native fillet on the top edge of the spline hole (S3 `edit_cap`).
3. A circular sketch on the flat part of the top cap, **far from the
   fillet** (its disk and a clearance band do not meet the fillet support).
4. A subtractive through extrusion of that circle: a second hole.
5. A native chamfer on the top edge of the new hole.
6. Save, reopen, and change the fillet radius of step 2 (replacement of an
   earlier operation, later operations replayed natively).

Acceptance: every step reports its engine; steps 4 and 5 are local (see
below); the step 6 replay keeps the cut and the chamfer; volumes match
independent oracles; the GUI and headless paths both pass with the shipped
limits.

## First operator: `NativeFeature::through_cut`

Input (semantic, never parent ids): the host sketch feature id and the
circle's entity id (lineage), the cap it starts from (`upper` of the base
feature), "through all". Steps:

1. **Locate.** Find the stored parents whose section footprint contains the
   quantized profile (exact containment of the circle's rational arcs in the
   footprint bounded by the parent's section sides). In the scenario the
   profile lies in one parent region of the ring plan (each of the four
   parents around the spline hole runs from the hole to the outline).
2. **Isolate by exact refinement.** Choose a parameter line of that parent
   (`u = c` or `v = c`, dyadic `c`) separating the profile and a clearance
   band from (a) the sides shared with the treated contour, (b) the support
   of every earlier cap edit on that parent (the treatment strip of `edit_cap`
   is bounded in the section parameter, known from the edit's side data), and
   (c) any other contour. Insert the knot to full multiplicity: the parent
   splits into two parents, exactly (knot insertion; the union is the same
   map). The part carrying the fillet is kept as is (exact restriction of
   the edited parent); only the isolated part is replaced. If no separating
   line exists, refuse `through_cut_not_isolated` (or fall back, below).
3. **Re-plan the isolated part locally.** The isolated part is a plain
   extrusion (separable map, `Extrusion::read` succeeds; it may carry the
   w knots inserted by earlier cap edits). Its section is a four-sided
   region with prescribed boundary curves (its exact sides, with their
   parametrization). Build the ring plan of "this region minus the disk":
   at most four patches around the new hole through the region corners,
   Coons interiors, outer sides = the prescribed curves unchanged (same
   controls, knots and weights, so the interfaces with the neighbours stay
   conforming), inner sides = the exact rational arcs of the circle. Extrude
   with the same `z(w)` and the same w knot vector as the replaced part.
4. **Certify.** Jacobian certificate (`jacobian3::verdict`) of every new
   cell; a proven fold or an inconclusive proof refuses (atomic).
5. **Record.** A new `NativeEdit` kind `through_cut` with its semantic
   request, its engine, and its provenance: parents **deleted** (the
   isolated part), **created** (the ring patches), **modified** (the split
   parent: exact restriction only), **unchanged** (all others,
   byte-identical). New boundary regions: `feature/<cut>/wall` (through
   wall of the new contour, lineage of the circle entity) and the cap
   regions of the cut patches, so `edit_cap` finds the new hole's contour.

Fallback (D-S3.2 rules, reported, never presented as native): when step 2
or 4 refuses, rebuild the section with the hole added to the recipe and
replay the native edits on that base (`NativeHistory::rebase`), reported
`edit_engine = section_rebuild`, `partition_change = section_changed`,
`fallback_reason`. This path is also the comparison reference of the tests
(same volume, same treated contours), not the target.

## Identities

- Request: `{kind: through_cut, sketch_feature, entities: [circle id],
  cap: {feature, upper}, extent: through}`; never coordinates or parent
  names. Replay after an earlier replacement re-resolves the request on the
  new state (the isolation line is recomputed, so the cut follows an
  earlier change as long as it stays isolated, else it is refused or falls
  back, reported).
- Parents created by the cut are named from the cut's lineage
  (`cut/<feature>/<entity>/patch<k>_layer<l>`); the split parent keeps its
  name with a split suffix; names of untouched parents never change.
- Host selection after the cut: the new hole's edges resolve through
  `pick_resolver` from the new regions, as for any contour.

## Certificates and tests

- Untouched parents byte-identical (per-parent digest before/after).
- Split parent: the two parts reproduce the original map exactly
  (evaluate both at shared rational points; knot-insertion identity).
- Exact interface conformity: every shared side has identical controls,
  knots and weights (existing interface audit).
- New cells: Jacobian certified; closed boundary shell; region coverage.
- Volume oracle: base volume minus the exact disk area times the height
  (circle area from the rational arcs, independent of the planner), minus
  the fillet volume measured before the cut (the fillet is not touched).
- Earlier treatments preserved: the fillet's parents byte-identical except
  for the exact split; its volume contribution unchanged.
- Refusals, atomic: profile crossing the fillet support or another contour,
  profile leaving the parent footprint, no isolating line, fold.
- Seeded generator (AGENTS §2.4): plates with a spline or circular hole and
  a treatment, random circles placed in admissible parent regions (at least
  50 instances), plus near misses (circle touching the clearance band);
  invariance under translation, axis permutation and scaling.
- Plugin: the existing face-profile cut route (`face_extrude.rs`) targets
  the native feature (`section_import`) instead of the prepared operand;
  headless script extending `scripts/headless_plugin/acceptance.py`; GUI
  reception as in S3.

## Reusable code

- `section_patches::edit_cap` and `native_cap::contour::Extrusion` (plain
  span reading, `z(w)`, treated pieces), `spans::split_at` (exact splits).
- The ring planner (`section_patches::mod`, `cuts.rs`, `coons.rs`) and its
  variants; `geometry::exact_circle`; `jacobian3::verdict`.
- `NativeHistory` (push/replace/remove, `rebase`), `NativeFeature` and the
  sidecar revisions (S3).
- `src/embedded_edge_edit/profile_cut.rs` (`cut_through_cap`,
  `CapThroughCut`) and `docs/capabilities/cap-through-cut.md`: profile
  quantization and tangency restoration (today with a full section rebuild).

## New work and open questions

- A ring plan of a region with **prescribed** curved outer sides (today the
  planner builds its own outer sides from a sketch). Needed for step 3.
- The isolation search (step 2) needs the section-parameter extent of each
  earlier edit's support, to be recorded by `edit_cap` (today implicit in
  the side data).
- Owner decisions: whether a cut that cannot be isolated may fall back to
  the reported section rebuild (recommended during development, as
  D-S3.2), and the clearance band (a multiple of `APPROX`, or the treatment
  size).
- Not in the first milestone: blind holes (floor parents), material
  addition, cuts crossing a treatment surface (refused).
