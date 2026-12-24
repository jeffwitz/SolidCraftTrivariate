# Project status

**24 December 2026 · Claim · strong IGA coupling against SolidCraft STEP FEM.**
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
| Material | [Regular sections](capabilities/regular-sections.md), [native parents](capabilities/native-nurbs-volumes.md) | No internal cut becomes a design wall. |
| Section intake | [Partial removal containment](capabilities/partial-removal-containment.md) before planning and restore | Reject unsupported stock intersections. No new Boolean construction. |
| Strong coupling pilot | Offline rational C⁰ trace elimination with independent STEP FEM | [Cycle](results/independent-cycle/README.md), [local refinement](results/local-leaves/README.md), [second pass](results/loaded-corner/README.md), [level faces](results/level-faces/README.md), [crossing bore](results/cross-step/README.md) and [closed profiles](results/closed-spline/README.md). Original M3 and M5 screens remain open. No host route change. |
| P1–P3 | [Refine](capabilities/section-refinement.md) and [search](capabilities/section-search.md) using one closure | Opt-in only. Keep [corner supports](capabilities/planner-corner-supports.md); no held-out claim. |
| P4 | [Locked height edits](capabilities/section-replay.md) and opt-in immutable revisions | Experimental; no format freeze, host undo or independent hole moves. |
| P5–P6 | Curves, pockets and route retirement remain open | No removal before independent U0 coverage, host and mechanical gates. |
| Delivery | [Native body and feature decisions](decisions/fixed-owner-decisions.md) | Active STEP or replay changes require full T3. CAD validity is not solver admission. |

## Current work

- Lot 0 rejects the five unsafe removals and a previously accepted revision.
  Local targeted checks only. Run T3 overnight before integrating replay changes.
- [Whole-part replay](reviews/2026-12-24-corpus25/README.md) reproduces the four development
  baselines with no wrong completed body. For layered assembly require
  [local strong continuity](reviews/2026-12-24-corpus25/README.md#local-strong-continuity)
  without mortar, Nitsche or propagating tensor cuts. Keep D8 and U0.
- [Offline strong coupling comparison](results/strong-coupling-fem/README.md)
  assembled seven solids, including two widths of one contracting layout.
  Eleven work gaps below 2%, only one load passes all stability gates.
  Keep the default unchanged. No production or peak stress qualification.
- [Shoulder bending](results/shoulder-bending/README.md) compares strong
  and propagated joins against independent STEP FEM on two bosses. Grading
  helps at 62k DOFs. Neither route meets the 1% budget stability limit on
  either part there. A separate 142k B2 pair meets the mechanical screens.
  Keep partial joins experimental.
- [Contracting cycle fields](results/contracting-fields/README.md) on M
  and its width variant M3 use one bounded transfer of analysis knots.
  Both satisfy work and displacement checks. Original stress gates remain
  open. Two finer cubic STEP meshes support the M local result. M3 opening
  stresses remain uncertain.
- [Independent layouts](results/independent-cycle/README.md) M4 and M5
  pass work, displacement and cycle checks. M4 passes all screens. M5
  misses opening stress and reference stability. A later short-wall test
  reduces the gap but changes 21 of 25 section spans. Defer the Rust port.
- [Local analysis refinement](results/local-leaves/README.md) keeps
  strong traces on unchanged straight extrusions. M5 opening tensor gap
  is 4.65% with 180,621 free unknowns versus 6.73% with 628,593 on
  the short-wall tensor grid. M6 passes its internal repeat at 7.25%.
  [Corner completion](results/local-leaves/closure.md) bounds closure
  to two modifying passes on the stated straight-edge class.
- [Loaded second pass](results/loaded-corner/README.md) on two
  single-opening plates passes all frozen checks. M7 and M8 active-site
  tensor gaps are 1.845% and 1.736%. The scaled condition estimate
  increases by at most 1.12% against repeated strips at equal marking.
  Prefer bisection first, then bounded completion if crossings persist.
- [Partial level faces](results/level-faces/README.md) on two
  rectangular solids pass all 58 frozen checks. Exact two-axis Q2
  restriction preserves the lower grid. Final nested solves use 23.7%
  and 35.2% fewer free unknowns than the aligned controls. Worst group
  stress gaps against host STEP FEM are 6.425% and 5.953%. The aligned
  controls do better just below the joint.
- [Circular cut crossing a pad edge](results/cross-step/README.md)
  passes 82 checks on a diameter and an offset chord. Both sections
  contain the bore. The nested route keeps the lower field grid fixed
  and uses 26.6% and 28.2% fewer unknowns than the aligned controls.
  A third STEP FEM confirms the offset case still benefits from alignment
  below the arc. Retain the below-arc check.
- [Closed profiles](results/closed-spline/README.md) share one offline annulus
  for conics and periodic cubics. All eight solids pass material and
  regularity checks. Seven pass mechanics including the concave crossing.
  The interior concavity needed a STEP wire check and missed FEM shoulder
  stability (9.122% vs 5%). The two finest FEMs differ by 1.228% there.
  Next split crossings inside a span. No production change or owner decision.
- #324 integrated #309–318 at `77871e1d`, the tree qualified by [18/18 suites](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51415877930).
- #326 integrated #319–322 and #325 at `c68d5d9d`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51435671201), [locked policy](capabilities/section-replay.md) covers all six proposals.
- #327 at `cf380df1`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51439087234) on the [validation gate](validation.md). Plain notes and already marked nightly revisions avoid redundant builds.
- #328 at `5a905a00`: [T2 + module checks](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51444142552), not T3. [Mixed openings](capabilities/section-bridges.md#reentrant-and-oblique-openings-in-separate-chambers): 19/20 A or B, one D8 refusal and a [conforming-view limitation](blockers/2026-12-23-contracting-section-view.md).
- P1 can bound curved maps. P3 is polygonal. Next: curved search, then locked hole moves. Keep D8; no waiver requested.
- The 502 inputs and reviewer examples are development only. No reserved draw,
  host permissions, solver admission or default planner switch.

[Previous status and evidence](archive/status-through-2026-12-23.md) are historical.
Keep this page short: replace the active line for a batch; put detailed evidence in the owning contract.
