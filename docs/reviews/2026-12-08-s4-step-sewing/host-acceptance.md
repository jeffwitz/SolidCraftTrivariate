# S4 SolidCraft host acceptance

Date: 2026-12-08. Headless package and D10 run built from `4b6f48a685af935be20d3529049a840ab813733b` on branch `luna/s4-host-acceptance`.

## Runtime and source

- SolidCraft CLI and desktop: `0.52.0`.
- Rust compiler: `rustc 1.99.1 (58cf8f9c3 2026-10-13)`.
- Pinned package tool: `wasm-tools 1.262.0 (e22db44da 2026-10-13)`, SHA-256 of the downloaded archive `655b8df67d54c3ef9b52fc237c4e94bbfbb5f5f43825245cb0940a7002a9ed65`.
- The coordinator's later candidate `0e0a91b017984020c264289c8ab4d0a30b8ff9c5` differs from the built source by removal of three test `#[ignore]` attributes and a rustfmt-only line wrap in `src/section_patches/through_cut/mod.rs`. No production behavior differs. The final package was built from the full production snapshot at `4b6f48a`.
- Plugin runtime limits were left at the package defaults. The runner explicitly unsets `RUNOP_LIMITS`.

## Commands and timing

The final headless run, with an empty isolated workspace, was:

```sh
scripts/headless_plugin/s4_step_acceptance.sh \
  /tmp/sct-step-d10-final-4b6f48a-rerun \
  /tmp/sct-step-tools/wasm-tools-1.262.0-x86_64-linux/wasm-tools
```

Exit status: `0`, with `failures 0`. Its package reused the already compiled release targets: the native CLI build took `0.05 s`, and the wasm package build took `0.05 s`. The earlier cold compile on the same production tree took `2m54s` for the native CLI and `4m18s` for the wasm plugin. SolidCraft commands have a `120 s` external wall limit and the whole scenario a `2400 s` wall limit; no timeout occurred.

Measured headless command times from the final run:

| Step | Result | Time |
|---|---|---:|
| Native plate extrusion | One closed body; native audit passed | 3.4 s |
| 1 mm spline-hole fillet | `native_parent_edit`, unchanged partition | 5.1 s |
| Independent 0.75 mm fillet used for the replacement oracle | Accepted; audit passed | 5.4 s |
| Radius-1 mm through cut centered at `(3,3)` | `section_rebuild`, `repartitioned`, reason `through_cut_parent_treated` | 21.1 s |
| 0.25 mm chamfer on the new circular hole | `native_parent_edit`, unchanged partition | 9.2 s |
| Near-miss cut in the fillet band | Refused `through_cut_meets_treatment`; source volume and saved file unchanged | 7.7 s |
| Replace the 1 mm fillet by 0.75 mm, undo, redo | Accepted; all 12 parents retained | 25.3 s |
| SolidCraft STEP export | 179,941 bytes | 0.1 s |
| SolidCraft STEP re-import, measure and save | One closed body | 2.0 s |
| FreeCAD/OCCT STEP import | One valid closed solid in one shell | 1.5 s |

The circle at `(3,3)` still follows the expected D10 `section_rebuild` path. Its removed volume was `25.132873 mm^3`, versus `π·1²·8 = 25.132741 mm^3`. The new-hole chamfer removed `0.212712 mm^3`, matching the Pappus oracle `0.212712 mm^3` at the reported precision.

The replacement retained the body identity and all 12 parents. The three volume readings around undo/redo were `6953.235295930864`, `6950.414718483133`, then `6953.235295930864 mm^3`; redo restored the replaced state. Audits of every saved native document passed, including the final `d10-6.sc` after replacement.

## STEP export and independent readback

The final edited body was exported with SolidCraft's `file.export` to STEP, then re-imported both by SolidCraft and independently by FreeCAD's Part module using Open CASCADE.

| Reader | Solids | Shells | Valid | Closed | Volume (mm³) |
|---|---:|---:|---|---|---:|
| SolidCraft 0.52.0 | 1 | — | — | yes | 6953.235295930863 |
| FreeCAD Part / Open CASCADE | 1 | 1 | yes | yes | 6953.235278044958 |

The native source volume was `6953.235295930864 mm^3`. The independent OCCT absolute difference was `1.7955e-5 mm^3` (relative difference `2.58e-9`). It is within the repository's existing `1e-6` relative STEP volume envelope (`0.00695324 mm^3` for this body). SolidCraft's own readback differed from the saved source by `6.9e-8 mm^3` using the six-decimal source value in the receipt. The STEP bounds were `[0,0,0]` to `[50,20,8] mm`.

The SolidCraft export file SHA-256 is `cdb14eb53feb883986ac3580117ccf700ae2411d8e0c735d2a5e6fae937db8c0`. The independent FreeCAD/OCCT result is in `occt-audit.json`; the combined receipt is `step-roundtrip.json` in the run workspace.

## Dedicated-profile GUI smoke

A separate `solidcraft --new-instance` process opened the saved final `d10-6.sc`, using isolated `XDG_DATA_HOME`, settings and control directories under the run workspace and control port `47831`. The owner’s live SolidCraft instance was not used. No GUI edit or save was issued: the saved source copy remained clean (`document.inspect` reported `dirty: false`).

The GUI's `plugin.list` showed the SolidCraft Trivariate fillet, chamfer, extrusion and other commands loaded. `inspect.measure` reported one closed body at `6953.235295930864 mm^3`. The authentic window capture is [s4-d10-gui.png](s4-d10-gui.png), SHA-256 `df3d76d3b6833eeb6a7509c43132e802e61883fe556d442e8b963b5613fd41c5`. It visibly shows the filleted spline opening, chamfered round through-hole and square through-hole.

**Visible host warning:** the browser displays warning markers, and `document.inspect` reports that SolidCraft repaired 22 imported face orientations because the loops disagreed with `same_sense`. The body remains closed and the native sidecar audit passes, but this import repair warning is not hidden or claimed resolved by the STEP-sewing change.

## Artifact hashes

| Artifact | SHA-256 |
|---|---|
| Production wasm component | `a4c81cc97220fe96c952654981217f6102cad82e4fa11cccbd9806c8e06624b2` |
| Packaged plugin ZIP | `3af78e93873bba5ce758dc039823302fa2e6d0a74492e4ca3fd8e6c4c3d75eda` |
| Final saved native document `d10-6.sc` | `72eae9d7809c7ef669c74ef3f5027515d23a9dacf37027837c7dec9f16d5a55c` |
| SolidCraft-exported STEP | `cdb14eb53feb883986ac3580117ccf700ae2411d8e0c735d2a5e6fae937db8c0` |
| STEP round-trip receipt | `483c61a0b4531f26542b14c0a2f843bf3f3648d26903a8e65c62584e70f676d6` |
| Acceptance log | `4c115c2a2605dcdf1b9c783e687c9bffba3401bc573eb54db5d7164ba2ffdced` |
| Native run artifact receipt | `cc5aec204880e35b41ff4df534e251fde27071a1a0408c14770c8fafdb49732a`; it records SHA-256 values for the staged and generated artifacts |

The run workspace is `/tmp/sct-step-d10-final-4b6f48a-rerun`. Its source document was not modified by the GUI smoke. No SolidCraft Boolean or host-only treatment was used; the recorded fillet and chamfer engines are `native_parent_edit`.

## Scope and limitations

This verifies the specified D10 host path, its native audits, an actual SolidCraft STEP export/readback, and a separate GUI load/visual check. It does not claim general qualification beyond this named D10 scenario. The pre-existing 22-face orientation repair warning remains visible. The GUI pass was a visual load and inspection, not a second GUI-operated editing transaction; replacement, undo/redo, export and audit were exercised in the isolated headless CLI workflow.
