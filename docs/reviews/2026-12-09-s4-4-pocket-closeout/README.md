# S4.4 blind-pocket closeout

Kind: Capability. Candidate branch `luna/close-native-blind-pocket`.

## Scope and status

- Base: `origin/main` at `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- Qualified production source for the package and headless run: `08aed004d1d39599d847b649b8a916643de8b9b6`.
- The candidate is not integrated in `main`.
- The connected kernel/history path and isolated-stock plugin path were distinct qualifications at the original closeout. A follow-on headless host run now exercises one planner-built two-parent partial-interface body; its admitted scope and remaining limits are recorded below and in the connected host report.
- The pushed branch is an integration stack over earlier pocket, connected-adapter, rim-treatment and history work. Its diff from `main` contains 3,526 net production lines across 21 production files, above the repository's roughly 800-line per-PR guideline. Treat it as a tested integration branch; split the reviewed stack into dependency-ordered PRs before merging. Nothing was pushed to `main`.

The STEP defect was in `split_raw_faces`: extraction selected only Bezier cells wholly inside each design-boundary region. A valid partial region whose bound crossed a parent span could therefore be omitted. The fix inserts missing region bounds into a temporary copy of the parent before extracting cells, then uses that same restricted representation for the region surface and its boundary curves. Empty or incomplete region coverage now refuses explicitly. Persistent parent controls, knots and identities are unchanged.

The candidate persists blind pockets as a typed `NativeOperation::BlindPocket` with the exact request and semantic face anchor. The compact/regular choice is not persisted; the compact five-parent construction is tried first and the existing certified regular construction remains the fallback. Pocket replacement replays later native edits atomically. A section rebuild that cannot reproduce a pocket refuses rather than dropping it.

## Native and plugin acceptance

The isolated SolidCraft headless scenario used an 8 x 8 x 5.25 mm native rectangular extrusion, a circular pocket of radius 1 mm and initial depth 1.5 mm, followed by a 0.0625 mm opening fillet. Replacing the pocket depth by 2 mm retained and replayed the fillet.

- Stock volume: `336 mm^3`.
- Initial pocket volume: `331.2876110196153 mm^3`, matching the analytic cylinder removal.
- Replaced pocket volume before the opening fillet: `329.71681469282044 mm^3`.
- Opening fillet removal: `0.005340653139967344 mm^3`.
- Final replayed volume: `329.71147403968047 mm^3`.
- The pocket used `CompactCoons` and five persistent parents. Both pocket and fillet reports remained `native` and used the trivariate kernel.
- Undo/Redo restored the expected pre- and post-edit volumes. Save/reopen retained the final volume and audit.
- The replayed body digest exactly matched direct construction at the same depth followed by the same fillet.
- The native split-edge STEP data from replay matched the direct construction. FreeCAD/Open CASCADE read one valid, closed solid; its volume was `329.7114743975525 mm^3` and its bounds were 8 x 8 x 5.25 mm.
- The audit recorded `blind_pocket (local_replacement)` followed by `cap_treatment (unchanged)`. An unattached sketch was refused atomically.

The headless acceptance covers a circular pocket on an isolated uniform rectangular extrusion with a persistent cap anchor. It does not qualify every body produced by the planner, non-circular profiles, or all connected-body selections.

## Isolated desktop GUI reception

An isolated SolidCraft 0.52 profile was used with the plugin package from the
qualified `78ea9c2` source (ZIP SHA-256
`f31667c94c99941d445e74160ebef7e7b0bca9731052830be8e9a52ce589a33a`). No
owner document or active application profile was touched. The visible
workflow built an 8 x 8 x 5.25 mm stock, created a circular `CompactCoons`
pocket with five parents, added an opening fillet, replaced the pocket depth,
replaced the fillet radius, exercised Undo/Redo, saved, closed and reopened
the document, and audited the reopened native body. The reopened body was
closed and clean (`dirty=false`); a further deeper replacement, Undo and
Redo also succeeded.

The GUI's shallower-depth probe found the remaining adapter defect at
`78ea9c2`: 2.5 to 2.75 mm succeeded, while 2.75 to 2.5 mm was refused by the
host-volume guard. The failed command left the current body, Undo state,
document SHA, and all 27 sidecar files unchanged. This is a real test failure
for bidirectional depth replacement on that revision, not a geometric
refusal. A separate follow-up plugin correction and fresh headless run are
recorded in [the depth-replacement report](../2026-12-09-blind-pocket-depth-replacement/README.md).
The corrected package was then tested in a fresh isolated GUI profile: 2.5 to
2.25 mm after a 0.1875 mm opening fillet passed, retained five native parents,
and replayed the fillet. Undo/Redo worked in-session, and save, close and
reopen restored the expected body and sidecar. Undo history across a process
restart was not qualified.

The saved GUI document is
`/tmp/solidcraft-gui-reception-78ea9c2-pfs_jszx/project/blind-stock-pocket-gui.sc`
(SHA-256
`b659650778e20fe965cf1550a62525ed035ff8f42cb49ed1cef66217c046f2e3`).
Authentic screenshots are
`/tmp/solidcraft-gui-reception-78ea9c2-pfs_jszx/solidcraft-pocket-saved.png`
and `.../solidcraft-pocket-reopened.png` (SHA-256
`dfa3e1df0d84fe4e7bd4a5113e71ff5f45556a705d2557c63ae92dee1d4f021e`).

The initial headless attempt stopped at a harness assertion that compared the replacement UUID with the pre-fillet pocket UUID. The active sidecar is created/bound by the subsequent fillet, so the script now compares the replacement to that active fillet sidecar and requires `identity == "kept"`, the same UUID, parent count and pocket support. The rerun then completed the full scenario above. No production code was changed to accommodate this assertion.

## Connected-body kernel qualification

The public connected adapter replaces one untreated target parent in a body with lateral partial interfaces and preserves all non-target parents byte-identically. The target must still satisfy the exact single-span quadrilateral-prism pocket contract; cap interfaces, embedded target edges and unsupported topology refuse.

`connected_blind_pocket` passed five tests, including 50 seeded partial-interface instances, swapped/flipped interface mappings, a nonzero target index, the explicit regular fallback, and typed atomic refusals. At the original closeout, the host acceptance did not yet build the two-parent input; the follow-on result is below.

## Follow-on connected-body host qualification

On test/documentation head `2f5596973f7d794fb3070bfb563064c343eeb47a`,
`scripts/headless_plugin/connected_l_profile.py` generated an L-shaped stock
through the native ring planner from an attached sketch. The two-parent,
10 mm uniform extrusion has one partial lateral interface. A pocket on its
single-span side arm succeeded through the plugin and native history with
`native_topology_edit`, `CompactCoons`, six result parents (`N + 4`), and
exact volume `1,250 - 2π mm^3`. The other, multi-span parent remained exactly
unchanged in the saved sidecar (299 bytes; SHA-256
`0ce4cb6dd57070e920c662b61028c0112ae6580325e7243a1fac7959bb9d11fd`). A
request in the multi-span core was refused atomically with
`connected_blind_pocket_target_not_single_span_prism`.

FreeCAD/OCCT read the native STEP as one valid, closed solid and its volume
agreed within `9.34e-9` relative. The default B-Rep box is conservative for
one B-spline support face: `BRepBndLib::Add` reports `16.0714286 mm` in X,
whereas `AddOptimal`, FreeCAD `optimalBoundingBox`, and all edge optimal boxes
report `15.0000001 mm`; the oversized face's optimal X maximum is
`13.5000001 mm`. This is not evidence that the trimmed solid exceeds the
stock, but exact box equality is not claimed. The adapter still classifies
entry from overall section height, so connected stocks with different local
frames or extents remain outside this witness.

See [the reproducible connected host report](../2026-12-09-connected-pocket-host/README.md).

## Partial-boundary STEP checks

The STEP split-edge exporter is the qualified export path for the new native geometry. The legacy `export_step()` compatibility diagnostic remains separate; its known rejection on the opening fillet is not treated as failure of the production split-edge path.

The focused `pocket_opening_rim` tests include the connected blind-pocket/rim export witness and multispan/non-unit restriction cases. They passed on the candidate. A native body is not refined persistently to make its boundary regions conform.

## Validation record

All Rust commands were run on the same candidate worktree. Cold compilation time is included where the command's wall time is stated.

| Command | Result | Duration |
| --- | --- | ---: |
| `cargo test --profile iter --locked --offline --test pocket_opening_rim --test native_blind_pocket_history --test s4_typed_history` | 15 passed, 2 ignored; pocket/rim 7 passed, history 5 passed, typed-history 3 passed | 188.80 s wall; test runtimes 0.91 s, 19.89 s and 1.75 s |
| `cargo test --profile iter --locked --offline --test pocket_opening_rim partial_interface_region_crossing_parent_span_exports_split_step -- --exact --nocapture` | 1 passed; two-parent affine witness has analytic volume `1,250 mm^3`, exports 11 faces and leaves both parents byte-identical | 3.81 s wall |
| `CARGO_DEV_TARGET_DIR=/tmp/sct-close-native-pocket-root/target/integration CHECK_PLUGIN=1 make check-integration` | Passed; includes format, native policy, fast Rust subset, reduced edge sweeps, replacement/atomicity checks and plugin tests (51 passed, 1 ignored) | 495.45 s wall |
| `CARGO_TARGET_DIR=/tmp/sct-close-native-pocket-root/target make check-published-geometry` | Passed; 67 fresh builds/audits/STEP exports, one historical publication, 301 downloads, 38 geometry-parity checks and 243 recipe replays | 451.98 s wall |
| `cargo test --profile iter --locked --offline --test connected_blind_pocket -- --nocapture` with `CARGO_TARGET_DIR=/tmp/sct-close-native-pocket-root/target/integration` | 5 passed | 183.06 s wall including compile; test runtime 2.78 s |
| `WASM_TOOLS=/tmp/sct-step-tools/wasm-tools-1.262.0-x86_64-linux/wasm-tools scripts/headless_plugin/build.sh /tmp/sct-pocket-final-2026-12-09` | WASM component and package built; isolated dry install passed | Cargo release build reported 3m 01s |
| `SOLIDCRAFT_RUNOP_TIMEOUT_SECONDS=120 timeout --signal=TERM --kill-after=10s 2400s python3 scripts/headless_plugin/blind_pocket.py /tmp/sct-pocket-final-2026-12-09 /tmp/sct-close-native-pocket-root/target/integration/release/solidcraft-trivariate` | Full isolated stock, pocket, fillet, depth replacement/replay, Undo/Redo, save/reopen, audit, STEP and OCCT readback passed | 21.7 s |
| `python3 -m py_compile scripts/headless_plugin/blind_pocket.py` | Passed | < 1 s |
| `CARGO_TARGET_DIR=/tmp/sct-close-native-pocket-root/target cargo test --profile iter --locked --offline --test blind_pocket` on test source `2aaddcb` (rebased on the depth-replacement fix) | 6 passed, 0 failed, 3 ignored; includes 50 skewed quadrilaterals and exact fallback-body equality | Test runtime 3.51 s; cold build 3m 29s |
| `python3 scripts/headless_plugin/connected_l_profile.py /tmp/sct-connected-lprofile-final-run3 /tmp/sct-close-native-pocket-root/target/integration/release/solidcraft-trivariate` | Planner-built connected host pocket, atomic core refusal, saved sidecar audit, unchanged neighbor and OCCT STEP check passed | Per-operation timings: extrusion 2.06 s, pocket 2.39 s, core refusal 1.14 s; total process about 10 s |
| `python3 -m py_compile scripts/headless_plugin/connected_l_profile.py scripts/headless_plugin/step_bbox_freecad.FCMacro` | Passed | < 1 s |
| `rtk git diff --check` | Passed on test/documentation head | < 1 s |

The package and acceptance inputs were built from `08aed00`. Their hashes are:

- Kernel CLI: `41b92507c22e3153af573c443209e426e63e1515667893a2d44c15537a577f64`.
- WASM component: `3d2034d85ca5aaecc7292a98bfa2789ed1272d70872ed318227929dcde4c71ac`.
- Plugin ZIP: `f31667c94c99941d445e74160ebef7e7b0bca9731052830be8e9a52ce589a33a`.
- Saved final document: `3a81482579af37ad4ce0172adb6ce32420257120483cf1a7c6119c7eec4c0018`.
- Final exported STEP: `a58bbb83dc2c632a887383ff2f6139ba593e601f90d4885c8c5175e5efff8317`.

The exhaustive `check-full` campaign was not run for this closeout. It is not required for this targeted candidate and remains a later global qualification.

## Open limits

- The candidate is not merged into `main` and requires review of the full branch diff, which includes the earlier pocket operator and connected-body adapter on which this closeout depends.
- Connected plugin behavior is qualified only for the planner-built uniform-height L witness targeting its single-span side arm; the multi-span core is an expected typed refusal. General connected target resolution and nonuniform local frames remain open.
- The isolated-stock GUI workflow is qualified for the recorded creation, deeper and shallower replacement, fillet replacement, in-session Undo/Redo and save/reopen sequence. Persistence of the host Undo stack across a process restart is not qualified. No general blind-pocket UI capability is claimed.
- Mechanical admissibility of the boundary-singular compact map remains limited to the separately documented IGA witness and protocol. This closeout is not a new mechanical claim.
- The legacy export compatibility path still refuses the opening-fillet geometry; the native split-edge exporter is the tested path.

## Reproduction

Run the commands in the validation table from the candidate worktree. The headless script creates all documents and sidecar revisions under its workspace argument and uses the CLI argument explicitly; it does not open or modify a user's document.
