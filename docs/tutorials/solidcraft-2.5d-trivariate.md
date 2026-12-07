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

![Native extrusion in SolidCraft](../figures/s3-gui/02-extrude.png)

*Extrude active sketch* (`extrude-active-sketch`) accepts polygons with
integral millimetre vertices only; use **Extrude** for splines.

## 3. Vertical edge fillet or chamfer

Select one vertical edge of the native body, then **Fillet** or **Chamfer**.
The section is treated (exact circle or line) and the body is rebuilt from
the section history (this is a section change: the planner runs again).

## 4. Top or bottom contour fillet / chamfer

Select **every** top (or bottom) edge of one contour, then **Fillet** or
**Chamfer**. Partial contours are refused with an explicit message.

![The six top edges of the spline hole selected](../figures/s3-gui/03-a-selection.png)
![Native fillet 2 mm on the spline hole](../figures/s3-gui/03-b-result.png)

Measured (fillet first):

| Step | Result | Edit | Volume (mm3) |
|---|---|---|---|
| Fillet 2 mm on the spline top | accepted | embedded | 27164.109 |
| Chamfer 1 mm on the outline top (reopened document) | accepted | embedded | 27061.442 (removed 102.667 = exact `P c^2/2 - 4 c^3/3`) |

![Chamfer 1 mm on the outline after the fillet](../figures/s3-gui/04-b-result.png)

Measured (chamfer first, other sizes): chamfer 1.5 mm on the outline then
fillet 1 mm on the spline: both accepted, embedded.

The result payload says how the body was obtained:

- **`edit_engine = native_parent_edit`**: a *native operation*. The
  kernel edited the stored NURBS parents of the previous state
  (`section_patches::edit_cap`): same partition, the parents' maps
  composed with the treatment, every new cell certified; the payload lists
  `changed_parents` and `unchanged_parents`.
- **`edit_engine = section_rebuild`** with a `fallback_reason`: the native
  edit was proven to fold (`native_cap_cell_folds`) or could not be
  certified on the existing partition, so the whole definition (every
  earlier treatment included) was rebuilt on another plan variant;
  `partition_change = repartitioned` when the partition differs. Never
  presented as native.
- **`partition_change = section_changed`**: a vertical-edge treatment
  changed the section itself; the base is replanned and the native edits
  replayed on it (a *section reconstruction*).
- A *topological modification* (a new hole or boss after treatments) is
  not available yet (S4 plan).

Measured (2026-12-07, `docs/reviews/2026-12-07-s3-integration/`): every
cap step of both scenarios was `native_parent_edit`, with the same
volumes as the earlier section rebuilds.

## 5. Modify an earlier operation

Select the same contour's cap edges again and apply a new size: the
treatment is **replaced** (payload `"treatment": "replaced"`). Measured:
fillet 2 mm replaced by 1.5 mm, embedded, 27083.424 mm3.

![Fillet replaced by 1.5 mm](../figures/s3-gui/05-replace-b-result.png)

The treated faces are ordinary host faces: selecting the fillet band gives
its faces (one per parent region), with no knot line inside the band.

![Fillet faces selected after reopening](../figures/s3-gui/15-fillet-faces-selected.png)

## 6. History, Undo/Redo, save and reopen

The import stores only a reference (`native_feature_ref_v1`) to an
immutable revision in the plugin's companion folder
(`native-<uuid>-<digest>.json`: the definition, the current NURBS body,
digests and certificate context). Undo and
Redo restore the stored states exactly (measured volumes 27083.424 ->
27061.442 -> 27083.424). Reopening a saved document reads the revision (digests and context
checked, no planner, no replay) and checks that the stored body's boundary
equals the import before any edit; an older timeline state (undo) still
finds its own revision; a third treatment on
the reopened document (bottom chamfer 0.5 mm on the spline) was accepted,
embedded, 27076.440 mm3.

## 7. Refusals

A request the kernel cannot construct is refused with its reason and the
body is unchanged; measured: fillet 20 mm on the spline of a 12 mm part ->
`native_cap_treatment_exceeds_layer` (shown by SolidCraft as a
notification), nothing saved, body unchanged.

![Refusal notification](../figures/s3-gui/12-refusal-b-result.png)

## What works, what rebuilds, what is experimental

| Capability | Status |
|---|---|
| Extrusion of lines/arcs/splines | works (planner, native) |
| Vertical edge fillet/chamfer | works, by section rebuild (planner) |
| Whole top/bottom contour fillet/chamfer | works natively (`native_parent_edit`: lines, exact arcs, certified splines, several contours of one cap); a proven fold is rebuilt and reported (`section_rebuild`) |
| Several contours of one cap, any sizes and order | works (localized height, 3D certificates) |
| Three equal fillets at a vertex (vertical edge + whole top contour) | works in the kernel (exact sphere, tests); not exercised in the plugin run |
| Replacement, Undo/Redo, save/reopen | works (headless and desktop runs, 2026-12-07) |
| Partial cap contours (only the edges at one corner) | refused |
| Large treatments facing each other in one block | refused (`cap_treatment_cell_folds`: an exact negative Jacobian on the fixed partition); paused, needs reparametrization |
| Persistence | sidecar revisions, reopen without the planner, undo/redo across saves |

## Limits observed in the plugin

- **Cost.** Measured 2026-12-07 with the shipped limits (10^11 fuel, 30 s):
  2-9 s per native command headless and 4-5 s in the desktop window; the
  reported section rebuild after a proven fold (user design: chamfer 1 mm
  then spline fillet 2 mm) 10.8 s.
- **Engine indicator.** `edit_engine`, `partition_change` and
  `fallback_reason` are in the command result (MCP, scripts); the desktop
  window does not display them for a successful command (only refusals
  appear, as notifications).
- **Parent interfaces on flat caps.** Knot lines never appear as host
  edges, but the interfaces between the parents of the ring plan are host
  edges on the planar cap faces (lines from the hole to the outline), since
  each parent region is one design face.

  ![Zoom: no knot line on the fillet band, parent interfaces on the cap](../figures/s3-gui/10c-zoom-fillet.png)
- Host warning "faces turned over": known writer issue P5 (awaits the
  owner), repaired by SolidCraft (warning sign on the body).
- Imports created by an older plugin build (`section_history_v1`) are
  refused ("no longer supported: delete the import and extrude again").

## Reproducing the runs

`scripts/headless_plugin/build.sh WORKSPACE`, then
`scripts/headless_plugin/acceptance.py WORKSPACE PREFIX fillet-first`,
`fallback.py` and `identity.py` (see their docstrings: copy a document into
the workspace first, never use the owner's original). The screenshots come
from an isolated desktop instance
(`scripts/solidcraft_compact_desktop.py PACKAGE DOCUMENT --profile DIR`)
driven through its control channel.
