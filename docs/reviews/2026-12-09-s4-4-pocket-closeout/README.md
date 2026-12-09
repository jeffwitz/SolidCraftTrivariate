# S4.4 blind-pocket closeout

Kind: Capability. Candidate branch `luna/close-native-blind-pocket`.

## Scope and status

- Base: `origin/main` at `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- Qualified production source for the package and headless run: `08aed004d1d39599d847b649b8a916643de8b9b6`.
- The candidate is not integrated in `main`.
- The connected kernel/history path and isolated-stock plugin path are distinct qualifications. The plugin did not receive the two-parent partial-interface witness; its end-to-end connected-body route remains open.
- The pushed branch is an integration stack over earlier pocket, connected-adapter, rim-treatment and history work. Its diff from `main` contains 3,526 net production lines across 21 production files, above the repository's roughly 800-line per-PR guideline. Treat it as a tested integration branch; split the reviewed stack into dependency-ordered PRs before merging. Nothing was pushed to `main`.

The STEP defect was in `split_raw_faces`: extraction selected only Bezier cells wholly inside each design-boundary region. A valid partial region whose bound crossed a parent span could therefore be omitted. The fix inserts missing region bounds into a temporary copy of the parent before extracting cells, then uses that same restricted representation for the region surface and its boundary curves. Empty or incomplete region coverage now refuses explicitly. Persistent parent controls, knots and identities are unchanged.

The candidate persists blind pockets as a typed `NativeOperation::BlindPocket` with the exact request and semantic face anchor. The compact/regular choice is not persisted; the compact five-parent construction is tried first and the existing certified regular construction remains the fallback. Pocket replacement replays later native edits atomically. A section rebuild that cannot reproduce a pocket refuses rather than dropping it.

## Native and plugin acceptance

The isolated SolidCraft headless scenario used an 8 x 8 x 5.25 mm native rectangular extrusion, a circular pocket of radius 1 mm and initial depth 1.5 mm, followed by a 0.25 mm opening fillet. Replacing the pocket depth by 2 mm retained and replayed the fillet.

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

This is a headless host acceptance. No desktop GUI session was run. The plugin scenario covers a circular pocket on an isolated uniform rectangular extrusion with a persistent cap anchor. It does not qualify every body produced by the planner, non-circular profiles, or connected-body host selection.

The initial headless attempt stopped at a harness assertion that compared the replacement UUID with the pre-fillet pocket UUID. The active sidecar is created/bound by the subsequent fillet, so the script now compares the replacement to that active fillet sidecar and requires `identity == "kept"`, the same UUID, parent count and pocket support. The rerun then completed the full scenario above. No production code was changed to accommodate this assertion.

## Connected-body kernel qualification

The public connected adapter replaces one untreated target parent in a body with lateral partial interfaces and preserves all non-target parents byte-identically. The target must still satisfy the exact single-span quadrilateral-prism pocket contract; cap interfaces, embedded target edges and unsupported topology refuse.

`connected_blind_pocket` passed five tests, including 50 seeded partial-interface instances, swapped/flipped interface mappings, a nonzero target index, the explicit regular fallback, and typed atomic refusals. The host route may dispatch to this kernel adapter through `NativeHistory`, but the current host acceptance does not build the two-parent input. Connected-body plugin behavior remains unqualified.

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

The package and acceptance inputs were built from `08aed00`. Their hashes are:

- Kernel CLI: `41b92507c22e3153af573c443209e426e63e1515667893a2d44c15537a577f64`.
- WASM component: `3d2034d85ca5aaecc7292a98bfa2789ed1272d70872ed318227929dcde4c71ac`.
- Plugin ZIP: `f31667c94c99941d445e74160ebef7e7b0bca9731052830be8e9a52ce589a33a`.
- Saved final document: `3a81482579af37ad4ce0172adb6ce32420257120483cf1a7c6119c7eec4c0018`.
- Final exported STEP: `a58bbb83dc2c632a887383ff2f6139ba593e601f90d4885c8c5175e5efff8317`.

The exhaustive `check-full` campaign was not run for this closeout. It is not required for this targeted candidate and remains a later global qualification.

## Open limits

- The candidate is not merged into `main` and requires review of the full branch diff, which includes the earlier pocket operator and connected-body adapter on which this closeout depends.
- The end-to-end plugin witness is isolated stock only. Connected partial-interface plugin input and desktop GUI remain unqualified.
- Plugin admission is limited to the currently implemented circular-profile, uniform-prism, cap-anchored route; no general blind-pocket UI capability is claimed.
- Mechanical admissibility of the boundary-singular compact map remains limited to the separately documented IGA witness and protocol. This closeout is not a new mechanical claim.
- The legacy export compatibility path still refuses the opening-fillet geometry; the native split-edge exporter is the tested path.

## Reproduction

Run the commands in the validation table from the candidate worktree. The headless script creates all documents and sidecar revisions under its workspace argument and uses the CLI argument explicitly; it does not open or modify a user's document.
