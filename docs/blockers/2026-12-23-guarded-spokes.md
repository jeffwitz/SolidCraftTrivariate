# Guarded section search: two lost layouts, no automatic switch

**Capability / stop rule, 23 December 2026.** Both exposed three-opening
sections are valid. A placement failure is not a geometric rejection. The
first L1 plan with P1 refinement (which does not promise treatment capacity)
can close them. The guarded P2 and P3 searches cannot. Neither body is
eligible for an automatic migration. Do not waive D8, change thresholds,
relabel these as invalid, special-case a silhouette or draw a reserved set.

## Reproduction and obstruction

Use `scripts/experiments/section_census/build.py`'s `corpus()` and pass
`section(jobs[name])` as one JSON line to the `section_census` example with
`P1`, `P2`, `bridge-sets` and `P3` in turn. P1 returns the actual body;
read planar points `(hx/w, hy/w)` from its controls. Both rectangles are
144 by 96; the first edge starts at the lower left. At the lower right,
the support covers one quarter of each incident side. D8 requires a quarter
of each support side to stay clear of all positive-distance controls. For
`cluster-22`, the 5/16 support reaches the cut vertex (123,16) exactly
(21/144 + 16/96 = 5/16); contact is not allowed. For `cluster-37`, the
5/16 support reaches y=30, crossing the automatic y=29.5 level. The 1/4
triangles are clear in both sections. These are geometric planning margins,
not requested fillet radii.

| Exposed name | P1 grade; spans | first conflicting control | clearance in mm | minimum in mm |
|---|---|---|---:|---:|
| `cluster-22` | A; 39 | (95131/673, 0) | 1781/673 | 9 |
| `cluster-37` | B; 40 → 80 | (144, 492/413) | 492/413 | 6 |

1. P2: ray and material-chord arrangements both close variant 2 but fail
   capacity. The six mobile trials do not recover a certified layout.
2. P3: offer entire opposite walls, including disconnected sets. Both the
   simple cyclic placement and its shared-endpoint variant fail to place
   compatible chambers and spokes. Each inventory has four sets: three
   singleton links and one double link. An independent Cartesian product
   with separating-axis tests agrees. No small-graph truncation. The overall
   search still reports `BudgetReached` for slides. This proves neither that
   no spoke placement exists nor that the sketches are impossible.

## Decision requested

Keep D8 and the zero-regression gate. Authorize a separate general proposal
that leaves some sectors unconnected and hands the residual **multi-sided**
faces to the existing L1 closer (recommended), or defer widening the search
and leave the new planner opt-in. The former must preserve every original
wall and trial, keep explicit budgets and repeat the independent tests on
all exposed cases. No third recovery attempt pending the decision. Curved
sections, realization persistence, blind pockets, U0 and release qualification
remain separate and open.

## Resolution

**23 December 2026, owner-approved follow-up.** The above failures of P2
and P3 stand. Instead of adding partial spokes, recover shared sides of
existing convex ring proposals in the same L1 closure. At `5c13cf4e`, both
inputs are B with 12 parents and 12 spans, no insertion, angular ceiling 14,
volume ceilings 18 and 16 respectively. See `guarded_convex_cut_recoveries_preserve_design_walls`
in `tests/section_bridges.rs`: both still encounter rejected D8 proposals;
all 13 authored walls survive in the winners under both tested similarities.
No relaxed reserve, no new closer, no blanket authorization to switch routes.
