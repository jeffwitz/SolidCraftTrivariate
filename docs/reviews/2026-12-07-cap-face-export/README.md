# Split-edge export: one host face per planar cap design feature

Date: 2026-12-07. Branch `claude/cap-face-export` (from `main` `a2d5788`).
Kind: Capability (host presentation). Open S3 item: "parent interfaces
shown as host edges on planar caps".

## Change

`NurbsBody::export_step_split_edges` (the STEP of a native SolidCraft
import) wrote one face per parent cap. Connected coplanar faces of one cap
design feature (regions normal to the extrusion axis: `cap_end`,
`cap_start`, pocket floors) are now merged into one planar face bounded by
the exact outer and inner loops of the set, with the existing
`host_planar_faces::group` (used by the host projection). Internal
interface edges are no longer referenced by any face (they remain as
unreferenced curve entities, as in the host projection path). Walls are
unchanged. `split_edge_face_regions` now follows the exported face order,
so the pick resolver keeps mapping host face ordinals to design regions (a
merged cap face reports its first member's region, same feature and role).

## Results

- `tests/cap_face_export.rs`: the 24 corpus bodies, the spline+square plate
  in three poses (quarter turns, translation, scale 2), after native cap
  fillets on both caps and after an S4.1 through cut: exactly one STEP face
  per cap feature; an independent STEP reading checks that every referenced
  edge curve bounds exactly two faces (closed 2-manifold); size below 1 MiB.
- `host_faces_are_design_regions_under_knot_refinement` updated to the new
  contract (one face per wall region in region order, one per cap feature).
- Example (owner-like spline part, S3 GUI revision with three edits): 34 →
  28 STEP faces (1 `end`, 1 `start`), 90 → 82 referenced edges, 212813 →
  209808 bytes.

## Host verification (isolated SolidCraft, own profile, port 47031)

- Headless `solidcraft-cli eval` and the desktop window, for the same
  revision exported before and after the change: identical host topology
  (28 faces, 62 edges, 82 kernel edges, closed, volume 27076.440 mm3, same
  pre-existing "18 faces turned over" warning of `same_sense = false` faces,
  STATUS host note).
- The current host already merges the coplanar cap faces of the old export
  on import (`file.insert_step`, `timeline.edit` of the import STEP, and the
  saved S3 GUI document reopened): no interface line on the caps in model
  or sketch mode in any of these. The lines of the S3 screenshot
  `docs/figures/s3-gui/10c-zoom-fillet.png` were not reproduced with this
  host; the change makes the exported STEP itself carry one face per cap
  design feature, independent of host healing.

## Owner

The STEP text of native imports changes (fewer faces): documents saved
before keep their stored STEP (D7: re-extrude or edit to refresh); the S3
document audit compares the displayed import with a fresh export, so it
reports a mismatch on unrefreshed documents. Published STEP files under
`docs/site/data` do not use this exporter and were not regenerated.
