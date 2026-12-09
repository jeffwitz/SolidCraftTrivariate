# Blind-pocket depth replacement volume check

Kind: Capability. Candidate branch `codex/s44-pocket-depth-decrease`, based
on the qualified S4.4 production endpoint `78ea9c2`.

## Defect

The headless and desktop routes could replace a pocket with a greater depth,
but refused a shallower replacement. `face_extrude::run` measured the body
that already contained the pocket, then `publish_cut_step` required the new
body's volume to be strictly smaller than that current result. Decreasing the
pocket depth increases volume relative to the old pocket, so the check used
the wrong comparison state.

`NativeFeature::replace_blind_pocket` was already correct: it replaces the
operation in a cloned history, reconstructs the pocket from the state before
that operation, replays all later edits, and commits only after the replay
succeeds. An isolated kernel test replaced a 2.5 mm pocket with a 2.25 mm
pocket, replayed its opening fillet, and matched the direct construction.

## Change

The SolidCraft adapter now allows a strictly larger output volume only when
the native transaction reports `operation = blind_pocket` and
`treatment = replaced`. Equal-volume results remain rejected. New cuts and
other cut paths retain the strict smaller-volume check. The import must still
be a distinct, closed body. This rule uses the typed native-history result;
the plugin does not construct or modify geometry.

The host runs plugin commands inside a transaction. Source inspection at
SolidCraft revision `765f26e0d1fc7c66a0d03ea2dae28ee3b65270b8` confirmed that
an error discards the scratch session and staged sidecar writes. A GUI
refusal at the old guard also left the saved document SHA and its 27 sidecar
files unchanged.

## Validation

The updated `scripts/headless_plugin/blind_pocket.py` creates a 2.0 mm pocket,
adds an opening fillet, then replaces the pocket depth with 1.5 mm. It verifies
the retained fillet, five persistent parents, Undo/Redo, save/reopen, native
sidecar audit, exact equality of the replayed and direct body digests, and
identical native STEP data. FreeCAD/Open CASCADE reads one valid closed solid.

| Check | Result | Duration |
|---|---|---:|
| `CHECK_PLUGIN=1 make check-integration` | Passed on this branch, including format, 20 library tests, 3 policy tests, fast Rust subset, reduced edge sweeps, replacement/atomicity checks, and 52 plugin tests (1 ignored) | about 8 min 48 s; individual receipts below |
| Complete plugin unit suite inside `make check-integration` | 52 passed, 1 diagnostic ignored | 15.44 s |
| `cut_volume_guard_allows_growth_only_for_pocket_replacements` | 1 passed | < 1 s |
| `cargo fmt --all -- --check`, `git diff --check`, Python syntax check | Passed | 5.32 s for integration format step; < 1 s each for the other checks |
| Fresh WASM/package build | Passed with shipped plugin limits | 1 min 36 s; WASM SHA-256 `781e79ebda6e11f9928e7c0d2c8753702b445b5160678be08459124fa34a615e`, ZIP SHA-256 `5993fd75a84b83097d0208d3f73843ebfebb94e0112795b6539439dd34574ee3` |
| Updated headless SolidCraft pocket workflow | Passed; 2.0 mm to 1.5 mm after a native opening fillet, replayed direct-body digest and native STEP data exactly, OCCT valid closed solid | 21.6 s |
| Desktop GUI with corrected package | Passed in a fresh SolidCraft instance: 2.5 mm to 2.25 mm after a 0.1875 mm opening fillet, native, closed, five parents; Undo/Redo in-session and save/reopen passed | Operation sequence completed in a few seconds; kernel-only time not isolated |

The desktop test ran in an isolated profile and on a copy. Its saved document
and user files were not modified. The candidate GUI document was
`/tmp/solidcraft-gui-reception-78ea9c2-pfs_jszx/project/blind-stock-pocket-gui.sc`
(SHA-256 `b659650778e20fe965cf1550a62525ed035ff8f42cb49ed1cef66217c046f2e3`).
The candidate package SHA-256 was
`f31667c94c99941d445e74160ebef7e7b0bca9731052830be8e9a52ce589a33a`.

The fixed headless document is
`/tmp/sct-depth-decrease-acceptance/blind-pocket-replaced.sc` (SHA-256
`7ab097d197464ea3ed4176207dca52ac8f4b3abfd45780a435eace73eeaae545`).
Its sidecar body digest is
`sha256:b3bb1c99b425c1b38bd347a3fa2705ca8daa54f7dfe5adc050acc9535aac93f0`,
equal to the direct depth-1.5-mm construction plus the same opening fillet.
The native STEP SHA-256 is
`165ce6049a583b3a7e681b0e0fb260af5861105654287ebdfa011c24ab4339e1`.
FreeCAD/Open CASCADE reports one valid closed solid with volume
`331.28227063692486 mm^3`.

The corrected package was also received in an isolated desktop profile. The
GUI replaced a 2.5 mm pocket with a 2.25 mm pocket after an opening fillet of
0.1875 mm. The result remained native and closed, used five parents, and
reported volume `307.6288725765 mm^3`; its opening fillet was replayed. Undo
restored `304.4872799229 mm^3`, and Redo restored the pocket result. The
document was saved, the application closed, and the document reopened with
the expected volume, timeline, plugin and sidecar revision.

The GUI copy is
`/tmp/sct-depth-decrease-acceptance/gui-reception/project/depth-decrease-2p25.sc`
(SHA-256
`9d02566f86b2bbdeb14214063bffb6b2cfeb5c664e08eda3fc4e693a41be3c44`). Its
active sidecar records pocket depth `9/4 mm`, opening fillet radius
`187500/1000000 mm`, and body digest
`sha256:df936ee721fc573bb46df24660521a21f7ddf077b2524a3027f0c6703a9042ca`.
The source document SHA-256 is
`b659650778e20fe965cf1550a62525ed035ff8f42cb49ed1cef66217c046f2e3`; it was
not modified. The post-reopen screenshot is
`/tmp/sct-depth-decrease-acceptance/gui-reception/depth-decrease-2p25-after-reopen.png`
(SHA-256
`956f84021bc3873faedae86335b4f15228403860a9ba025e22c698be78a2b785`).
The installed ZIP SHA-256 was
`5993fd75a84b83097d0208d3f73843ebfebb94e0112795b6539439dd34574ee3`;
`solidcraft-cli plugin check` accepted it with an SVG icon warning only.

Undo/Redo of the depth replacement was verified in the creation session. After
restart, the highest Undo entry belonged to a host Show/Hide action; the
persisted undo stack itself was not qualified across application restart. The
native pocket definition, replayed fillet, saved document and sidecar were
verified after reopen.

The integrated command was:

```bash
CARGO_DEV_TARGET_DIR=/tmp/sct-close-native-pocket-root/target/integration \
  CHECK_PLUGIN=1 make check-integration
```

The validation receipts ran from `11:58:37 UTC` through `12:07:24 UTC` on
2026-12-09. `check-dev-library` passed 20 tests (140.96 s), the plugin policy
tests passed 3/3 (108.11 s), the fast Rust subset passed, all three reduced
edge sweeps passed (9.77 s, 17.70 s, 11.51 s), the replacement and atomicity
checks passed, and the complete plugin test suite passed (52/52, one ignored;
15.44 s). The exhaustive `check-full` campaign was not run.

## Limits

This does not qualify non-circular profiles, arbitrary connected-body local
frames, reconstruction fallback after a pocket, or persistence of the host
Undo stack across application restart. The S4.4 stack and this fix remain
unmerged; `main` was not changed.
