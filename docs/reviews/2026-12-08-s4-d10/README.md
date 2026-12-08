# S4 D10: reported rebuild of an independent through cut

Date: 2026-12-08. Branch `claude/s4-d10-fallback` (on `main` `af90426`),
validated revision `0adf20f` (clean tree, receipts not cached). Library and
plugin report only; not checked in SolidCraft headless or GUI.

## Checks (`summary.txt`)

| Command | Result | Time |
|---|---|---|
| `s4_cut_fallback`, `s4_typed_history`, `s4_through_cut`, `s4_isolation_witness`, `section_patches` | pass (3+1, 3, 6+1, 1, 41+29 ignored) | 664 s |
| D10 full generated campaign (60 classified circles) | pass | 440 s |
| `make check` | pass | 490 s |
| `CHECK_PLUGIN=1 make check-integration` | pass (plugin 47 tests) | 58 s |

## Full campaign (fillet 1 mm on the spline hole, seeded circles)

- 42 accepted with the disk volume: 29 local (`native_topology_edit`), 13
  by reported rebuild (`section_rebuild`, `through_cut_parent_treated`).
- 2 refused `through_cut_meets_treatment` (disk within radius + fillet of
  the spline contour), 16 refused `through_cut_meets_contour` or
  `through_cut_centre_not_in_material` (disk crossing a wall).
- 23 independent cuts whose rebuild the section path could not build,
  refused atomically with the section path's own code (capacity, not
  geometry; listed in `d10-full-campaign.txt`): 16
  `section_patches_no_ring_plan`, 5 `cap_treatment_cell_folds`, 2
  `cap_treatment_weights_changed`. Of the 36 cuts that needed the fallback,
  13 were rebuilt: the section planner's capacity on these sections is the
  limit of D10, not the independence proof.
- No independent input was refused with an interaction code; no input in a
  treatment band was accepted.
