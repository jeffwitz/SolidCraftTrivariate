# Designing a 2.5D part with the trivariate kernel in SolidCraft

Audience: a CAD user or engineer. Status of 2026-12-07 (branch
`claude/overnight-s3`). Every number below comes from runs actually executed
on that date (headless SolidCraft, the plugin built from the branch with the
shipped limits: 10^11 fuel, 30 s guest time); the logs are in
`docs/reviews/2026-12-07-overnight-acceptance/`. No screenshot is included:
the runs were headless, and fabricated screenshots are not acceptable.

## What the kernel builds

An extrusion of a closed sketch (an outline and through holes, lines, arcs
and splines) becomes a **native trivariate NURBS body**: a few volume
parents (at most four around each hole, see
`docs/figures/kernel/ring-planner-two-holes.svg`), exact rational maps,
every cell certified. SolidCraft displays its boundary; the body status is
shown as `native`. Edge treatments are applied to that body by the plugin.

## 1. Sketch

Draw the outline and a hole in one sketch on the XY origin plane (for
example a rectangle and a closed spline). Curved spans are put on a
`2^-10` mm grid (certified approximation, at most `APPROX` = 1 µm).

## 2. Extrude (native)

Plugin command **Extrude** (`solidcraft-trivariate.extrude`), operation
*New body*, depth 12 mm. Result on the test part (rectangle 67 x 37 mm with
a spline hole): one closed body, 27213.579 mm3, 12 host faces (one per
design region: knots are never host edges).

*Extrude active sketch* (`extrude-active-sketch`) accepts polygons with
integral millimetre vertices only; use **Extrude** for splines.

## 3. Vertical edge fillet or chamfer

Select one vertical edge of the native body, then **Fillet** or **Chamfer**.
The section is treated (exact circle or line) and the body is rebuilt from
the section history (this is a section change: the planner runs again).

## 4. Top or bottom contour fillet / chamfer

Select **every** top (or bottom) edge of one contour, then **Fillet** or
**Chamfer**. Partial contours are refused with an explicit message.

Measured (fillet first):

| Step | Result | Edit | Volume (mm3) |
|---|---|---|---|
| Fillet 2 mm on the spline top | accepted | embedded | 27164.109 |
| Chamfer 1 mm on the outline top (reopened document) | accepted | embedded | 27061.442 (removed 102.667 = exact `P c^2/2 - 4 c^3/3`) |

Measured (chamfer first, other sizes): chamfer 1.5 mm on the outline then
fillet 1 mm on the spline: both accepted, embedded.

The result payload of the plugin reports two separate facts:

- **`edit_engine`**: `section_rebuild` (the body is rebuilt from the
  section history: base recipe, then the cap treatments) today; the native
  parent editor (`native_parent_edit`, `section_patches::edit_cap`, which
  edits the stored parents directly) exists in the library and is not yet
  routed in the plugin;
- **`partition_change`**: `unchanged` (same plan as the untreated body;
  parents away from the treated contour are byte-identical) or
  `repartitioned` (the treatments could only be certified on another plan
  variant; reported, never silent; see
  `docs/blockers/2026-12-07-base-plan-pinning.md`).

The runs above were recorded before this split, with the former single
field `edit_kind = embedded`, which meant `section_rebuild` +
`unchanged`.

## 5. Modify an earlier operation

Select the same contour's cap edges again and apply a new size: the
treatment is **replaced** (payload `"treatment": "replaced"`). Measured:
fillet 2 mm replaced by 1.5 mm, embedded, 27083.424 mm3.

## 6. History, Undo/Redo, save and reopen

The import feature stores a section history (`section_history_v1`: base
recipe, vertical steps, cap treatments, and the plan variant used). Undo and
Redo restore the stored states exactly (measured volumes 27083.424 ->
27061.442 -> 27083.424). Reopening a saved document replays the recorded
plan variant (trusted replay, no re-certification) and checks that the
rebuilt boundary equals the import before any edit; a third treatment on
the reopened document (bottom chamfer 0.5 mm on the spline) was accepted,
embedded, 27076.440 mm3.

## 7. Refusals

A request the kernel cannot construct is refused with its reason and the
body is unchanged; measured: fillet 20 mm on the spline of a 12 mm part ->
`cap_treatment_exceeds_height`, nothing saved, body unchanged.

## What works, what rebuilds, what is experimental

| Capability | Status |
|---|---|
| Extrusion of lines/arcs/splines | works (planner, native) |
| Vertical edge fillet/chamfer | works, by section rebuild (planner) |
| Whole top/bottom contour fillet/chamfer | works (plugin: section rebuild), partition `unchanged` when certified on the base plan, otherwise reported `repartitioned` |
| Several contours of one cap, any sizes and order | works (localized height, 3D certificates) |
| Three equal fillets at a vertex (vertical edge + whole top contour) | works in the kernel (exact sphere, tests); not exercised in the plugin run |
| Replacement, Undo/Redo, save/reopen | works (headless run above) |
| Partial cap contours (only the edges at one corner) | refused |
| Large treatments facing each other in one block | refused (`cap_treatment_cell_folds`: an exact negative Jacobian on the fixed partition); paused, needs reparametrization |
| Native edits from a stored body without its recipe (`edit_cap`, `NativeHistory`) | library only: lines, exact arcs, certified splines, several contours of one cap, replacement/removal by native replay |

## Limits observed in the plugin

- **Cost.** Each command rebuilds the stored state (operand check) and the
  new one. With the trusted replay only the new state is certified; the
  measured commands took 15-31 s wall time including load and install
  (guest limit 30 s). A request near the admissible limit (chamfer 6 mm
  against a 2 mm spline fillet) reached the 30 s guest limit instead of a
  kernel refusal; the body stayed unchanged.
- Host warning "faces turned over": known writer issue P5 (awaits the
  owner), repaired by SolidCraft.
- Bodies created by an older plugin build are refused ("the stored section
  history does not reproduce the selected feature"): delete the import and
  extrude again.

## Reproducing the runs

`scripts/headless_plugin/acceptance.py WORKSPACE PREFIX fillet-first`
(see its docstring: copy a document into the workspace first, never use the
owner's original).
