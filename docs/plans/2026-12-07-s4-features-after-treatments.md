# S4: features after treatments (specification draft)

Kind: Capability (plan). Status: draft for the owner; no major S4
development before S3 is accepted.

## Goal

Edge treatments need not come last. After a native fillet or chamfer, the
designer can add a through hole, a blind hole, fill a hole, extrude material
or start a new extrusion from a design face, then treat again, without
losing the earlier treatments.

## Model (extends `native_feature_v1`)

`NativeFeature` is already a base feature plus an ordered list of native
edits on successive bodies. S4 generalizes the edit:

- `NativeEdit` gains a kind: `cap_treatment` (today), `through_cut`,
  `blind_cut`, `fill`, `boss` (later), each with semantic references
  (design features, cap sides, sketch entity ids), never parent ids.
- Each edit records the parents it **created, modified and deleted**
  (provenance), the engine (native local edit, or reported rebuild) and its
  certificates.
- A topological edit (new hole) changes the partition locally: the parents
  around the new contour are replaced; the others stay byte-identical; the
  earlier treatments on untouched parents are kept as they are, those on
  replaced parents are re-applied by replay of their semantic requests.

## Reference scenario

A plate with a spline hole and its top fillet (S3), then a second through
hole drawn on the flat part of the top cap: the cut changes the topology
locally without erasing the fillet; then a chamfer on the new hole.

Qualification steps:

1. Library: `NativeFeature::through_cut(profile)`: a local ring re-plan of
   the parents the profile crosses (the ring planner on the affected
   region only, interfaces to untouched parents preserved exactly), then
   replay of the cap edits whose support intersects the replaced parents.
   Tests: untouched parents byte-identical, fillet volume preserved, cut
   volume oracle, refusals when the profile meets a treatment surface.
2. Plugin: the existing face-profile cut route (`face_extrude.rs`,
   `EmbeddedThroughCut`) targets the native feature instead of the
   prepared operand.
3. SolidCraft: the scenario above, save, reopen, a treatment of the new
   hole.

## Reusable code

- `src/embedded_edge_edit/profile_cut.rs` (`cut_through_cap`,
  `CapThroughCut`) and `docs/capabilities/cap-through-cut.md`: profile
  quantization and tangency restoration, rebuild of the section with a new
  `remove` operation and `rebase` of the recorded treatments (today a full
  section rebuild).
- `src/face_profile_cut_history.rs`, `src/face_profile_treated_cut.rs`:
  cut histories on treated rectangular stocks.
- The ring planner (`section_patches::mod`, `cuts.rs`, `coons.rs`) and its
  plan variants; `NativeHistory::rebase` (replay of native edits on a new
  base); `edit_cap` (local edits with exact interface preservation).

## Limits (stated, not hidden)

- A local re-plan restricted to the affected parents is new work: today
  only whole-section rebuilds exist (`rebase`). Until it exists, a cut
  after a treatment is a reported `section_rebuild` (the treatments are
  replayed natively on the new base: no loss, but not local).
- No general 3D Boolean engine.
- Profiles crossing a treatment surface (fillet band) are refused.
