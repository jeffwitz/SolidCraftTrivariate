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

**Correction (owner review, 2026-12-08).** The first campaign
(`d10-full-campaign.txt`, revision `0adf20f`) stopped after 60 accepted or
interaction-refused attempts: the 23 rebuilds refused by the planner were
not counted, so "60" understated the attempts. The campaign now counts
every classified attempt and asserts the reference breakdown
(`d10-campaign-83.txt`, same seed, same inputs):

| Class | Count |
|---|---|
| Classified attempts | 83 |
| Geometrically independent | 65 |
| - built locally (`native_topology_edit`) | 29 |
| - rebuilt by the section path (`section_rebuild`, `repartitioned`, `through_cut_parent_treated`) | 13 |
| - rebuild refused by the planner (capacity, not geometry) | 23: 16 `section_patches_no_ring_plan`, 5 `cap_treatment_cell_folds`, 2 `cap_treatment_weights_changed` |
| Justified interaction refusals | 18: 2 `through_cut_meets_treatment` (fillet band), 16 `through_cut_meets_contour` / `through_cut_centre_not_in_material` (wall) |

Every accepted cut removes the disk volume; every refusal leaves the
feature unchanged; no independent input is refused with an interaction
code and no input in a band or across a wall is accepted. Of the 36
independent cuts that needed the fallback, 13 were rebuilt: the section
planner's capacity is the limit of D10.

## SolidCraft headless (`headless/`, shipped WASM limits)

Script `scripts/headless_plugin/s4_d10.py`; package built by
`scripts/headless_plugin/build.sh` from the D10 code (wasm `a250d273...`,
zip `1fa4715e...`, `headless/package-sha256.txt`); plate with the
SolidCraft periodic spline hole and a square hole.

| Step | Result | Time |
|---|---|---|
| 1 native extrusion | 6982.110416 mm^3 | 3.3 s |
| 2 fillet 1 mm, spline hole | `native_parent_edit` | 4.9 s |
| 3 circle (3, 3) r 1 in a fillet-moved parent | `section_rebuild`, `repartitioned`, `fallback_reason through_cut_parent_treated`, 6 parents replaced, 10 created; removed 25.132873 vs pi r^2 h 25.132741 | 18.7 s |
| 4 chamfer 0.25 mm of the new hole | **refused** `nonmanifold split boundary edge` (exporter defect below; the run took 2309.8 s wall time this time, 4.5 s for the same refusal in an earlier run: host stall not diagnosed) | - |
| 5 near miss (15, 16) r 0.8 in the fillet band (on the step-3 document) | refused `through_cut_meets_treatment`; volume and document file unchanged | 3.3 s |
| 6 fillet replaced 1 -> 0.75 mm (step-3 document; the rebuilt cut replayed) | `replaced`; volume change -2.820578 vs -2.820518 for the same replacement without the hole | 21.0 s |
| audits (`check_native_feature_document.py`) of documents 1, 2, 2b, 3, 6 | all pass (definition reproduces the body, digests, STEP) | - |

Also found while choosing the circle: of seven independent candidates
probed on this plate, four rebuilds exceeded the shipped plugin runtime
limit (about 30 s) and one rebuild was refused by the planner
(`cap_treatment_cell_folds`, circle (15, 17.5)); the section-path rebuild
is slow in WASM.

## Defect found: chamfer of a rebuilt hole breaks the split-edge export

The body after the chamfer validates, but `export_step_split_edges`
refuses `nonmanifold split boundary edge` (library reproduction:
`rebuilt_hole_chamfer_exports_a_closed_split_edge_step`, ignored, fails on
this revision). The chamfer splits the `w` span of a parent next to the
outline at 7.75 mm; its neighbour across the interface that ends on the
outline keeps one treatment span 7..8 mm whose straight vertical boundary
edge has a non-affine rational parametrization, and the exporter cuts a
straight edge at a foreign vertex only when its parametrization is affine
(`linear_form`). Fix (exporter, not done here: owned by the cap-face
work): cut a straight edge at any rational vertex on it, or write straight
edges as lines. Planner circles of the corpus chamfer and export.
