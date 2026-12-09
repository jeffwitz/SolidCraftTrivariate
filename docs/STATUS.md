# Project status

Updated: 2026-12-09. Current published `main`: `4b18dac7d505254195e0f63120e79c419f67c7e6`.

## Current goal

Qualify compact circular blind pockets on persistent NURBS parents, compose them with connected bodies, and establish what is mechanically admissible for the boundary-singular compact map. Keep each candidate on a review branch until its complete scope is verified. The STEP sewing/orientation work is closed; do not reopen it without a new reproducible defect.

The campaign checkpoint and exact branch/test table are in
[`docs/reviews/2026-12-09-night-pocket-campaign/README.md`](reviews/2026-12-09-night-pocket-campaign/README.md).

## Candidate branches (not merged into `main`)

| Work | Current evidence | Status and limits |
|---|---|---|
| [Compact circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/compact-blind-pocket) | Five-parent Coons fill is the default when certified; nine-parent fill remains an explicit automatic fallback. Three generated families cover 50 centered, 50 varied-center/radius/depth, and 50 skewed non-rectangular convex quadrilateral prisms; the added family also requires 50 atomic near-miss refusals. The latest focused target passed 6 tests, 3 ignored on `e221184`; one FreeCAD/OCCT witness imported as a valid closed solid. A test-only branch records a deterministic `RegularNine` fallback seed and checks exact equivalence with forced fallback. External volume validation remains a single-witness result. | Kernel candidate. Mechanical evidence is a separate single-witness claim. No `NativeHistory`, sidecar or SolidCraft route. Capability tip: `d09ac04`; [skew-generator branch](https://github.com/jeffwitz/SolidCraftTrivariate/tree/codex/quadrilateral-blind-pocket-generator) `35cab56`; fallback-test branch: `6ed17db`. |
| [Connected blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/connected-compact-pocket) | Public kernel API; 50 generated two-parent cases, a multi-neighbor/reversed-map case, a nonzero target-index/target-second-side case, and the nine-parent fallback case. Neighbors and lateral interfaces are checked exactly. The combined connected-pocket/opening-rim targets passed 9 tests, 2 ignored on `fef41f7`; the tested connected code tree is `f4a702b`. | Kernel candidate, stacked on the compact-pocket branch. Opposite-cap interfaces, arbitrary interface decompositions, NativeHistory/plugin integration remain unsupported. Documentation tip: `7f17e71`. |
| [Compact S4.3 band selector](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/s43-band-selector) | Opt-in selector tries four fixed normalized bands in order; focused witness and seeded 50-pose invariance test passed 50/50 on `9df3ff4`. The complete `s43_compact_field` target ran: 3 passed, 5 ignored; 57.32 s test time and 258.74 s cold wall. The 50-pose test was run separately. | Does not change editor/plugin defaults and does not persist a selected band. Integration checks remain unrun. |
| [Blind-pocket IGA claim](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga) | M1 and M3 pass for one frozen Rust witness. Original q20/depth-8 M2 is indeterminate for compact completed cases. A separately frozen Duffy q20/q24 reference passes all 24 compact/regular × r1/r2/r4/r6 × q5/q8/q12 combinations. | Claim is limited to the 6 × 8 × 5 mm witness and frozen field/material. The r4/r6 Duffy command produced all result records in 3710.47 s, but its process exit code is unavailable. Final report tip: `c6ab775`. |
| [Blind-pocket opening rim](https://github.com/jeffwitz/SolidCraftTrivariate/tree/codex/pocket-opening-rim) | Kernel API calls the native cap editor on the selected `blind_wall` opening. Fifty seeded connected bodies pass at `r/16`; discrete `r/12` and `r/8` sweeps pass for fillet and symmetric chamfer (200/200 edits). Exact transform invariance and preservation of the floor, neighbors and interfaces are checked. Combined connected/rim targets pass 9 tests, 2 diagnostics ignored on `fef41f7`. | Kernel candidate only; the discrete tested sizes do not prove a continuous acceptance range or monotonicity. Case index 7 (state seed `0xadcac756ddb7562b`) at `3r/16` is refused for a certified negative Jacobian (`native_cap_cell_folds`). A separate ignored STEP regression reproduces split-shell nonmanifold failure. No NativeHistory/plugin route is qualified. Current branch: `fef41f7`. |

## Owner decisions

| ID | Status | Decision |
|---|---|---|
| Native kernel/host responsibility | Decided | The kernel owns native trivariate geometry and construction. The host resolves selections and applies results; no silent SolidCore fallback on a native body. |
| Approximation allowance | Partly decided | Certified approximation is allowed for non-rational offsets; the numeric `APPROX` default remains unresolved. Exact work may proceed; do not admit approximate general-spline offsets without the bound. |
| Native operand persistence | Deferred for blind pockets | Preserve existing persistence until an additive pocket operation/sidecar contract is approved. A proposal is available on `luna/propose-blind-pocket-native-history`; no schema or plugin change is authorized by this campaign. |
| Singular maps | Decided | Geometric validity, map regularity and analysis admissibility are separate. A characterized boundary singularity is not alone a geometric rejection; the actual analysis profile must be qualified. |
| Compact pocket fill | Decided | Use five persistent parents when the compact construction is geometrically certified; use nine only as an explicit deterministic fallback when the compact candidate fails in an allowed candidate-specific way. |
| STEP | Closed | The boundary representation is derived from the native volume. Do not change STEP code or NURBS parents without a new demonstrated defect. |

## Capability matrix

| Capability | Scope | Status |
|---|---|---|
| Compact circular blind pocket | One untreated, single-span extruded quadrilateral parent; exact circular request with positive clearance and planar blind floor | Candidate branch; generated geometry checks pass; mechanical qualification remains a separate single-witness result. |
| Connected circular blind pocket | One untreated quadrilateral prism target in an otherwise valid connected body; lateral interfaces only | Candidate branch with public kernel entry point. Axial-cap interfaces are typed refusals. |
| Compact cap-field band selection | Existing qualified cap editor's admitted inputs; opt-in finite search of candidate bands | Candidate branch; 50-pose generated invariance test passed. Not a default editor behavior. |
| Blind-pocket opening rim | Native fillet or symmetric chamfer of a circular opening on a connected two-parent prism, at tested discrete size ratios `r/16`, `r/12` and `r/8`, with exact frame and positive floor clearance | Candidate kernel API; seeded tests pass at those tested points. No continuous size range or monotonicity is claimed. A `3r/16` case has a certified fold refusal. Repeated treatment replacement, lower floor rim, host/history are not qualified. |
| NativeHistory / plugin workflow for blind pockets | Pocket creation, replay, replacement, save/reopen, Undo/Redo | Not implemented; persistence-format decision is pending. |

## Open blockers and constraints

- The compact floor has four declared boundary-singular parameter edges. Its geometry and one external STEP witness are checked; analysis admissibility beyond the single frozen IGA witness is not established.
- The original compact M2 q20/adaptive-depth-8 error reference remains indeterminate. Duffy integration is a separate preregistered method; do not merge the two result sets or relax either convergence gate.
- Connected pockets currently refuse interfaces on either target cap. Multiple arbitrary neighbors per face and general body topologies are not qualified.
- The axial-cap refusal is intentional: current interface records pair rectangular parameter-domain patches, while the pocket splits a cap into a disk and annular sectors. A safe next class would transfer only an exact rectangular cap patch wholly inside one unchanged sector, away from both the disk and sector seams; merely deleting the guard would break coverage.
- The pocket opening-rim kernel constructor now exists on a review branch, but no NativeHistory or plugin route is available. Never route it through SolidCore.
- Connected-pocket/rim STEP export remains blocked: on the untouched two-parent source, split-shell `edge 6` has one use at the upper-cap/side intersection; legacy export succeeds. The exact raw-ring mate or subdivision mismatch is not yet isolated. After pocket/rim edits, split-shell also reports a one-use edge; legacy export rejects the fillet block net. This is a boundary-representation limitation, not evidence that the native edit is invalid.
- No blind-pocket operation is persisted or exposed in the SolidCraft plugin. An additive NativeHistory proposal is published at `f7ddfb7`; the owner must approve a format/sidecar decision before implementation.
- All candidate branches remain separate from `main`. No desktop acceptance, `make check`, or `make check-full` is claimed by this campaign.

## Next step

Review the candidate branches. Decide whether to approve the additive `BlindPocket` NativeHistory/sidecar contract before any persistent plugin route is added. In parallel, continue the kernel opening-rim class at the tested discrete sizes, and fix connected-body split-shell export as a separate boundary-topology task. Keep larger requests certificate-driven; the current tests do not justify a continuous upper-size rule.
