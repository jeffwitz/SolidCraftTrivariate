# Project status

Updated: 2026-12-09. Published `main` remains at
`4b18dac7d505254195e0f63120e79c419f67c7e6`.

## Current goal

Qualify compact circular blind pockets on persistent NURBS parents and
compose them with connected bodies. Separate geometric validity, map
regularity and analysis admissibility. Keep candidate branches reviewable;
do not infer that branch-local work is already in `main`.

The current connected-pocket evidence is recorded in
[`docs/reviews/2026-12-09-connected-blind-pocket/README.md`](reviews/2026-12-09-connected-blind-pocket/README.md).

## Candidate capability matrix

| Capability | Current scope and evidence | Status |
|---|---|---|
| [Compact circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/compact-blind-pocket) | Five-parent rational Coons fill when certified; explicit nine-parent fallback. Two active generated families cover 50 centered and 50 varied requests. One witness was read by FreeCAD/OCCT. | Candidate branch `d09ac04`; no history/plugin route; general IGA admissibility unqualified. |
| Connected circular blind pocket | Public `section_patches::blind_pocket_in_connected_body` API. 50 generated cases, target at nonzero index/second interface side, and compact-storage fallback; compact and connected tests passed on merged tree `f4a702b`. | Candidate branch, stacked on compact fill. Opposite-cap interfaces remain refused. |
| [Compact cap-band selector](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/s43-band-selector) | Opt-in search over four normalized bands; focused case and 50/50 pose/scale invariance test pass. | Candidate branch `9df3ff4`; editor/plugin defaults and history unchanged. |
| [Blind-pocket IGA claim](https://github.com/jeffwitz/SolidCraftTrivariate/tree/luna/night-pocket-iga) | M1 and M3 pass for one frozen Rust witness. Original M2 fixed reference is indeterminate for compact. Duffy q20/q24 results pass at levels 1/2; levels 4/6 still running. | Claim limited to one witness; no generalized mechanical qualification. |
| Blind-pocket rim treatment | A prior probe failed in the request classifier before reaching a geometric constructor. | Reopened on a fresh branch based on `f4a702b`; not qualified. |

## Owner decisions

| Decision | Status | Contract |
|---|---|---|
| Kernel vs host | Decided | Native geometry is constructed by the kernel; the host resolves selections and applies results. No silent SolidCore fallback on a native body. |
| Compact pocket fill | Decided | Prefer five persistent parents when geometrically certified; use nine as an explicit deterministic fallback for allowed compact-candidate failures. |
| Singular maps | Decided | Geometry validity, map regularity and analysis admissibility are separate. A boundary singularity needs explicit characterization and analysis evidence for each claimed profile. |
| STEP | Closed | The STEP boundary is derived from the native volume. Reopen only for a new reproducible exporter defect. |
| Pocket history/persistence | Pending owner review | A proposal for an additive `NativeHistory` operation exists on `luna/propose-blind-pocket-native-history`; no persistent format or plugin change was made. |
| Approximation allowance | Partly decided | Certified approximation is allowed, but the default `APPROX` bound remains unresolved. |

## Open blockers

- The compact floor has four declared boundary-singular parametric edges. Geometry is certified on the admitted pocket class, but analysis beyond the frozen witness is not established.
- Original compact M2 fixed-Gauss/adaptive-depth integration remains indeterminate. Duffy results are separately preregistered; do not combine methods or relax gates.
- Connected pockets currently reject target-cap interfaces. Arbitrary interface partitions and general connected topologies are not qualified.
- The blind-pocket rim selection/classification path is still under investigation. It must remain a native kernel path and refuse atomically when unsupported.
- NativeHistory, save/reopen, Undo/Redo and the SolidCraft plugin route await approval of the additive persistence contract.
- No candidate branch has been merged to `main`; this campaign did not run `make check`, `make check-published-geometry` or `make check-full`.

## Next step

Finish the frozen Duffy refinement matrix with the adapter SHA, command,
environment and logs. Continue the kernel-only blind-pocket rim investigation
from the composed public API. After geometry is qualified, request owner review
of the NativeHistory proposal before implementing persistence or host routing.
