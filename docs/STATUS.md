# Project status

**24 December 2026 · Capability · complete native parts from SolidCraft histories.**
Check the final material against an independent B-rep. Keep S7 separate
and the unified section planner opt-in.

## Active contracts

- [Fixed owner decisions D1–D10, U0 and U1](decisions/fixed-owner-decisions.md) remain binding.
  One native geometry per recipe revision; deform before repartitioning;
  keep design identities. Rust production only. No fallback around D8.
- Read [CAD to IGA](rtd/reference/cad-to-iga.rst), the [edge handoff](plans/2026-12-04-hard-problems-handoff.md)
  and the [embedded cap contract](plans/2026-12-06-embedded-cap-contract.md) for geometry work.
- [Validation gates](validation.md) · [active specifications](capabilities/) · [blockers](blockers/).

## Capability matrix

| Area | Available | Boundary / next proof |
|---|---|---|
| Material | [Regular sections and concave disk spans](capabilities/regular-sections.md), [native parents](capabilities/native-nurbs-volumes.md) | No internal cut becomes a design wall. |
| Section intake | [Partial removal containment](capabilities/partial-removal-containment.md) before planning and restore | Reject unsupported stock intersections. No new Boolean construction. |
| Lot 2 | [Physical-height columns](capabilities/layered-columns.md) and [transverse contour intersections](capabilities/transverse-contours.md) | Opt-in. Ordered through cut across a polygonal height change with two rational events. Field qualification remains open. |
| P1–P3 | [Refine](capabilities/section-refinement.md) and [search](capabilities/section-search.md) using one closure | Opt-in only. Keep [corner supports](capabilities/planner-corner-supports.md); no held-out claim. |
| P4 | [Locked height edits](capabilities/section-replay.md) and opt-in immutable revisions | Experimental; no format freeze, host undo or independent hole moves. |
| P5–P6 | Curves, pockets and route retirement remain open | No removal before independent U0 coverage, host and mechanical gates. |
| Delivery | [Native body and feature decisions](decisions/fixed-owner-decisions.md) | Active STEP or replay changes require full T3. CAD validity is not solver admission. |

## Current work

- [Frozen offline study](results/native-column-traces/protocol.md) on the actual
  PR 335 parents. Compare native and locally enriched trace spaces separately.
  No host change or owner decision.

- [Layered replay](reviews/2026-12-24-corpus25/README.md#physical-height-columns)
  completes 21 of 22 layered histories, including raised material and the
  full-width step. The separate chamfer route brings the native union to
  22 of 25 known examples. No default change. No owner decision.
- [22 crossing histories](reviews/2026-12-24-corpus25/crossings.csv) now build
  whole bodies from uncut profiles. Both SolidCraft STEP and independent
  FreeCAD constructions agree on material in the development replay.
  This separate set adds no cases to the 25. Next verify [local strong continuity](reviews/2026-12-24-corpus25/README.md#local-strong-continuity)
  on the actual native traces. Keep D8 and U0. No owner decision.
- Lot 0 rejects five unsafe removals and a previously accepted revision.
  All five are explicit CLI refusal tests after the first qualification failure.
  Await the separate [overnight T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51674436416) before integration.
- #324 integrated #309–318 at `77871e1d`, the tree qualified by [18/18 suites](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51415877930).
- #326 integrated #319–322 and #325 at `c68d5d9d`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51435671201), [locked policy](capabilities/section-replay.md) covers all six proposals.
- #327 at `cf380df1`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51439087234) on the [validation gate](validation.md). Plain notes and already marked nightly revisions avoid redundant builds.
- #328 at `5a905a00`: [T2 + module checks](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51444142552), not T3. [Mixed openings](capabilities/section-bridges.md#reentrant-and-oblique-openings-in-separate-chambers): 19/20 A or B, one D8 refusal and a [conforming-view limitation](blockers/2026-12-23-contracting-section-view.md).
- P1 can bound curved maps. P3 is polygonal. Next: curved search, then locked hole moves. Keep D8; no waiver requested.
- The 502 inputs and reviewer examples are development only. No reserved draw,
  host permissions, solver admission or default planner switch.

[Previous status and evidence](archive/status-through-2026-12-23.md) are historical.
Keep this page short: replace the active line for a batch; put detailed evidence in the owning contract.
