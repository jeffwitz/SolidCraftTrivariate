# Blocker: STEP export for connected blind-pocket rim treatments

Status: open. This blocker concerns the derived boundary representation; the
native pocket and opening-rim operations remain available in the kernel test
scope. No parent controls, knots or geometry were changed to work around it.

## Reproduction

At the connected-pocket/opening-rim code tree based on `f4a702b`, case index 0
from `tests/pocket_opening_rim.rs::generated_case` creates a connected two-
parent prism. The pocket operation returns six parents. Independent fillet and
symmetric-chamfer edits at `radius/16` each produce a native result.

The retained ignored regression is
`connected_blind_pocket_and_opening_rim_export_split_step` in
`tests/pocket_opening_rim.rs`. Run it explicitly:

```bash
cargo test --profile iter --locked --offline --test pocket_opening_rim \
  connected_blind_pocket_and_opening_rim_export_split_step \
  -- --ignored --exact --nocapture
```

It is expected to fail until the export blocker is fixed. On candidate code tip
`23d6dd5`, the observed results were:

| Body | Split-edge STEP | Temporary parent STEP |
|---|---|---|
| Connected source | `nonmanifold split boundary edge` | Exported |
| Pocket | `nonmanifold split boundary edge` | Exported |
| Pocket + fillet | `nonmanifold split boundary edge` | `legacy view incidence: invalid block net` |
| Pocket + chamfer | `nonmanifold split boundary edge` | Exported |

The split-edge path reaches `split_shell::sew`. The observed
`nonmanifold split boundary edge` branch means that the offending edge has a
boundary-use count other than two. The separate
`inconsistent split boundary winding` error was not observed. The public
nonmanifold error does not identify the offending edge or faces, so the exact
incidence mismatch has not yet been localized.

## Independent import of available files

The temporary legacy STEP files for the source, pocket and chamfer were read
with FreeCAD 26.3.0 / OCCT. Each produced one valid, closed solid and one shell.
The source volume was `28512 mm^3`. For the pocket, OCCT reported
`25616.70822986487 mm^3` versus the Rust test-side independent volume oracle
`25616.707640198714 mm^3` (relative difference `2.3018811e-8`). For the
chamfer, OCCT reported `25610.294130586 mm^3` versus
`25610.29355930238 mm^3` (relative difference `2.2306797e-8`). The fillet had
no temporary STEP file to import. These values qualify only this witness and
the legacy exports that were successfully produced.

The temporary STEP artifacts and FreeCAD macro were kept under `/tmp` and are
not repository deliverables. The Rust ignored regression is the reproducible
repository-side diagnostic; rerun the independent import after a supported
export path becomes available.

## Attempts and next action

Two distinct serialization paths were exercised. Split-edge export fails on
the connected source before any pocket edit. The temporary legacy path
successfully serializes the source, pocket and chamfer, but fails on the
filleted result. This is not evidence that the volume geometry is invalid, and
it is not a reason to route a native body through SolidCore.

The next exporter task should report the face pair and edge-use records for
the first failed incidence on the source, then add a positive split-edge
regression for the source, pocket, fillet and chamfer. Until that is fixed,
keep this capability kernel-only and do not claim complete STEP or plugin
acceptance.
