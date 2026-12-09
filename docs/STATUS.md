# Project status

Updated: 2026-12-09. Current published `main`: `4b18dac7d505254195e0f63120e79c419f67c7e6`.

## Current goal

Qualify compact circular blind pockets on persistent NURBS parents, compose them with connected bodies, and establish what is mechanically admissible for the boundary-singular compact map. Keep each candidate on a review branch until its complete scope is verified. The STEP sewing/orientation work is closed; do not reopen it without a new reproducible defect.

The campaign checkpoint and exact branch/test table are in
[`docs/reviews/2026-12-09-night-pocket-campaign/README.md`](reviews/2026-12-09-night-pocket-campaign/README.md).

## Candidate branches (not merged into `main`)

| Work | Current evidence | Status and limits |
|---|---|---|
| [Compact circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/compact-blind-pocket) | Five-parent Coons fill is the default when certified; nine-parent fill remains an explicit automatic fallback. Two active seeded generators cover 50 centered and 50 varied-center/radius/depth requests. The full `blind_pocket` target passed 5 tests, 3 ignored on `55bd84f`; a one-witness FreeCAD/OCCT audit found one valid closed solid. A test-only branch records a deterministic `RegularNine` fallback seed and checks exact equivalence with forced fallback. | Kernel candidate. Analysis admissibility remains limited to one frozen witness. No `NativeHistory`, sidecar or SolidCraft route. Latest capability branch tip: `d09ac04`; fallback-test branch: `6ed17db`. |
| [Connected blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/connected-compact-pocket) | Public kernel API; 50 generated two-parent cases, a multi-neighbor/reversed-map case, a nonzero target-index/target-second-side case, and the nine-parent fallback case. Neighbors and lateral interfaces are checked exactly. The composed `blind_pocket` + `connected_blind_pocket` targets passed 5/3 ignored and 5/0 on one merged tree. | Kernel candidate, stacked on the compact-pocket branch. Opposite-cap interfaces, arbitrary interface decompositions, NativeHistory/plugin integration remain unsupported. Tested code tree: `f4a702b`; current documentation-only tip: `7f17e71`. |
| [Compact S4.3 band selector](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/s43-band-selector) | Opt-in selector tries four fixed normalized bands in order; focused witness passed and the seeded 50-pose invariance test passed 50/50 on `9df3ff4`. | Does not change editor/plugin defaults and does not persist a selected band. Full target and integration checks remain unrun. |
| [Blind-pocket IGA claim](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga) | M1 and M3 pass for the single frozen Rust witness. The original fixed-Gauss/adaptive-depth M2 reference is indeterminate for the compact fill. The separately preregistered Duffy q20/q24 method passes all r1/r2 cases and all six compact r4/r6 × q5/q8/q12 cases; regular r4/q5 also passes while the other regular r4/r6 cases run. | Claim applies only to the 6 x 8 x 5 mm witness and frozen field/material. Do not infer general mechanical admissibility. Current branch tip at checkpoint: `c48d97d`. |
| Blind-pocket rim treatment | The focused public-API probe reaches the native cap editor and returns typed `native_cap_unknown_wall` for the upper rim of `feature/pocket/wall`; the current role filter excludes `blind_wall`. | Reopened on a branch based on `f4a702b`; no rim-treatment capability is qualified yet, and the geometric preservation obligations are being checked before any production change. |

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
| Compact circular blind pocket | One untreated, single-span extruded quadrilateral parent; exact circular request with positive clearance and planar blind floor | Candidate branch; generated geometry checks pass; mechanical qualification remains limited to the frozen witness. Compact Duffy refinements 4/6 pass, regular refinements 4/6 are still in progress. |
| Connected circular blind pocket | One untreated quadrilateral prism target in an otherwise valid connected body; lateral interfaces only | Candidate branch with public kernel entry point. Axial-cap interfaces are typed refusals. |
| Compact cap-field band selection | Existing qualified cap editor's admitted inputs; opt-in finite search of candidate bands | Candidate branch; 50-pose generated invariance test passed. Not a default editor behavior. |
| Blind-pocket opening rim | Circular rim of a blind pocket | Under investigation; classification/lineage gap remains. |
| NativeHistory / plugin workflow for blind pockets | Pocket creation, replay, replacement, save/reopen, Undo/Redo | Not implemented; persistence-format decision is pending. |

## Open blockers and constraints

- The compact floor has four declared boundary-singular parameter edges. Its geometry and one external STEP witness are checked; analysis admissibility beyond the single frozen IGA witness is not established.
- The original compact M2 q20/adaptive-depth-8 error reference remains indeterminate. Duffy integration is a separate preregistered method; do not merge the two result sets or relax either convergence gate.
- Connected pockets currently refuse interfaces on either target cap. Multiple arbitrary neighbors per face and general body topologies are not qualified.
- The pocket opening-rim operation does not yet reach a native constructor for the persistent-body schema. Never route it through SolidCore.
- No blind-pocket operation is persisted or exposed in the SolidCraft plugin. A proposed additive NativeHistory contract requires owner review before implementation.
- All candidate branches remain separate from `main`. No desktop acceptance, `make check`, or `make check-full` is claimed by this campaign.

## Next step

Finish the frozen Duffy refinement matrix and report it with the adapter SHA, command, environment and logs. Verify the connected branch's composed-tree tests. Continue only the generic kernel rim-treatment path; stop with a precise blocker if the representation/lineage boundary prevents it. Then present the NativeHistory proposal for owner decision before any persistent or plugin route is added.
