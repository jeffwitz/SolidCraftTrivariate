# Project status

**26 December 2026 · Capability · Checked column construction and STEP.**
Check the final material against an independent B-rep. Keep S7 separate
and the unified section planner opt-in.

## Active contracts

- [Local IGA treatment cells](decisions/2026-12-26-iga-treatment-cells.md) · 26 December 2026, owner decision. Extra volumes belong exclusively to the meshing recipe. The design must contain the complete treatment independently. The public slot and loaded annular boss prototypes remain external. General support construction and loaded concave qualification are open. No owner decision pending.
- [Concave fillet stress decision](decisions/2026-12-26-concave-fillet-stress.md) · 26 December 2026. Check strip compatibility and both field conditions together. Probe every incident side and separate loads ending on contact. External loaded diagnostics exist for all three shapes. The non-affine Rust field and product gates remain open. No product admission or further threshold decision.
- [Fixed owner decisions D1–D10, U0 and U1](decisions/fixed-owner-decisions.md) remain binding.
  One native geometry per recipe revision; deform before repartitioning;
  keep design identities. Rust production only. No fallback around D8.
- Read [CAD to IGA](rtd/reference/cad-to-iga.rst), the [edge handoff](plans/2026-12-04-hard-problems-handoff.md)
  and the [embedded cap contract](plans/2026-12-06-embedded-cap-contract.md) for geometry work.
- [Validation gates](validation.md) · [active specifications](capabilities/) · [blockers](blockers/).

## Capability matrix

| Area | Available | Boundary / next proof |
|---|---|---|
| Material | [Regular sections and concave disk spans](capabilities/regular-sections.md), [native parents and checked coefficient widths](capabilities/native-nurbs-volumes.md) | Explicit wide construction covers regular column charts, assembled incidence, JSON and split-edge STEP. Host storage remains i64. No internal cut becomes a design wall. |
| Section intake | [Partial removal containment](capabilities/partial-removal-containment.md) before planning and restore | Reject unsupported stock intersections. No new Boolean construction. |
| Ordered cells | [History, arrangement and assembly](capabilities/material-cells.md) | Explicit `--cells`, `--cells-relative` and `--placed` (relative contacts, source continuity, hidden events, planar retries). General spline and plugin routes unchanged. |
| SolidCraft columns | [History translator](capabilities/solidcraft-column-timeline.md) and decimal recipe intake | Candidate only. Require independent host verification. |
| Lot 2 | [Overlay and curved separation](capabilities/planar-overlay.md), [two corners](capabilities/two-corner-columns.md), [separators](capabilities/column-separators.md), [cavity supports](capabilities/cavity-supports.md), [oblique gaps](capabilities/projected-hole-gaps.md), [smooth rims](capabilities/smooth-stock-collar.md) and [bounded curved and straight tools](capabilities/bounded-events.md) | Opt-in only. Keep exact and displaced bodies separate. |
| Column heights | [Local closure](capabilities/column-height-closure.md) for affine extrusions | Offline. No global field qualification. |
| Column weights | [Fixed clocks](capabilities/column-weights.md) and [explicit normalization](capabilities/column-clocks.md) | Internal weights only. Cross-column analysis admission remains open. |
| Concave contact | [Nonmatching transfer](results/concave-rails/transfer.md) and [step and blind pocket study](results/concave-rails/README.md) with closed-span signs, strong traces and independent FEM | Synthetic Python fixtures only. No product treatment or solver switch. |
| Column mechanics | [Rust strong field](capabilities/column-elasticity.md) on vertical columns through cubic planar degree | Offline distributed support and load. Face conditions and FieldCraft remain open. |
| Field | [Strong trace study](results/native-column-traces/README.md) on stored extrusions | Offline enriched field. Direct rational Q2 identification fails. No default solver change. |
| P1–P3 | [Refine](capabilities/section-refinement.md) and [search](capabilities/section-search.md) using one closure | Opt-in only. Keep [corner supports](capabilities/planner-corner-supports.md); no held-out claim. |
| P4 | [Locked height edits](capabilities/section-replay.md) and opt-in immutable revisions | Experimental; no format freeze, host undo or independent hole moves. |
| P5–P6 | Curves, pockets and route retirement remain open | No removal before independent U0 coverage, host and mechanical gates. |
| Delivery | [Native body and feature decisions](decisions/fixed-owner-decisions.md) | Active STEP or replay changes require full T3. CAD validity is not solver admission. |

## Current work

- [PR #362](https://github.com/jeffwitz/SolidCraftTrivariate/pull/362) integrated #360–362 at 7a86339f1. [T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52013217184) passed all ten suites and verification at ac12fd0a4. Both trees are 9fa5492faeee91e6fbf2e787c3df866d518effa4. This run excludes the later optional cubic work.

- [Loaded partial rails](results/concave-rails/transfer.md) · In the Python experiment, nested cubic traces pass on the variable-pressure step and laterally loaded annular boss. Retain the failed coarse step and the [unresolved free end](blockers/2026-12-26-free-end.md). Local stress is reference-limited and the shelf misses the displacement target even after grading. Preserve the thresholds. No product admission or pending owner decision.
- The separate offline Rust branches `capability/cubic-column-field` (ea593709a) and `capability/column-stress-refinement` (59ae44743) cover vertical columns only. The optional two-grid stress indicator has no error guarantee. The quadratic default stays available.

- [Cubic transfer across partial walls](results/cubic-partial/README.md) · Two public vertical solids under the column load. Both pass sampled strong-trace and non-affine checks. The first 5 to 2.5 mm FEM control is unstable on the stacked bosses. The additional 2.5 to 2 mm work and displacement checks pass on both. Cut-boss stress remains unresolved. See the separate Rust follow-up above. No host change or pending owner decision.

- [Smooth cubic fields](results/concave-rails/cubic.md) · Four primary and four refinement comparisons pass on unchanged maps. Keep the three failed coarse rows. Pause the Q2-specific fillet port. Target degree-independent extraction and smooth cubics inside each span with strong traces, both contact rows and automatic grading. Preserve the existing vertical solver. See the subsequent transfer experiment for lateral loading and free ends. Many-block lab data remain open. No product change or owner decision pending.

- [Contact spacing replay](results/concave-rails/spacing.md) · The frozen graded grids pass the sampled limits, including transfer to the axial boss. The supplementary strip-only change reproduces the three reviewed loads while retaining quadratic neighbour refinement. Carry both grids into full-map Rust replay. Lateral loading, a terminating rail and automatic refinement remain open. No product change or owner decision pending.

- [Loaded concave rails](results/concave-rails/README.md) · Frozen step with an oblique partition and blind pocket, plus a nonuniform pressure check. The fine samples meet the numeric thresholds. Both preceding levels fail. The earlier boss remains exploratory. Local component errors approach 5% of the tensor peak and jumps across incident volumes remain measurable. Keep the two smooth-contact rows and whole-body field controls. Next port the full map, pressure, contact rows and automatic grading to Rust, then rerun the gates including the boss before product admission. No owner decision pending.

- [Wide column construction](capabilities/material-cells.md#checked-wide-construction) runs the shared planner, native assembly, JSON and split-edge STEP with checked i128 controls. Use `wide_columns HISTORY STEM --placed` for the independent replay. The 11 public mechanics histories, 16 boss cases and five width probes matched the experimental native bytes, contacts, clocks and STEP data sections. Independent FreeCAD construction with the declared placements gave one valid solid and zero measured difference in both directions for each. The five width probes used `check_placed_cells.magnified_limits`. The seeded constructor test covers 50 boxes in two frames. These are engineering regressions. Keep ordinary storage and host defaults until the private replay and full T3. No new shape classes before the mechanics gates.

- [Column elasticity](capabilities/column-elasticity.md) now reads checked native bodies offline. On the 11 public bodies at 4 and 6 mm the Rust regression matched every active count and the prototype work to within 4.33e-12 relative. All eleven now come from the Rust wide constructor. The snapshot is a regression expectation only. Next mechanics gate is a real clamp and face pressure against independent FEM. No host solve or private replay is implied.

- [Wide body replay](capabilities/native-nurbs-volumes.md#checked-parent-coefficient-storage) checks complete coverage, declared interface maps, orientation and lossless JSON. On the eleven new public histories, sixteen step-through-boss cases and five width probes the checked experimental builder supplied 32 assembled inputs. The ordinary Rust library read all 596 volumes including 122 outside i64. Replay the same histories through the wide builder to check parity. Prioritize mechanics before new shape classes. The external field prototype uses volumetric loads and support. Its private solve results have not been independently replayed here.

- [PR #359](https://github.com/jeffwitz/SolidCraftTrivariate/pull/359) integrated #338–359 into main at `3d328109b`. All 22 PRs are merged. [Full T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51922395963) passed all ten groups and final verification on `08c557c75`. The merge has the identical tree `274768bfd9b1dc60d7f88b93123aad5cad08e897`. The [initial run](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51921189742) failed on 15 opt-in fixtures. [Explicit column replay](validation.md#column-recipes-in-the-published-geometry-replay) now requires their atomic legacy refusals and positive native reconstruction. All 280 records passed locally and in CI. The new route remains opt-in.
- The independent reviewer reports 117/150 and 11/32 disks in the standard build, 131/150 and 23/32 disks in the checked width experiment. The frozen draw required 115/150, 21/32 disks and zero incorrect solids. Only the experiment passed. Private histories were unavailable here. Replay this same draw after the production migration and check parity before changing defaults.

- [Parent coefficients](capabilities/native-nurbs-volumes.md#checked-parent-coefficient-storage) support checked i128 and arbitrary integer control nets. The new reader round-tripped 506 parent records in 25 JSON files, including 112 outside i64. Exact extraction produced 1,376 spans. Inputs came from the checked width experiment (five limits, 16 two-boss histories) and the standard build (four public controls) at `5b0b3e497`. This checks individual volumes only. Keep the assembled route opt-in and its ordinary storage unchanged. The wide constructor now carries those controls through assembly and export.

- [Planar column symmetries](capabilities/material-cells.md#planar-column-symmetries) retry rejected columns in signed frames and disclose the generated quadrant clock on the individual placement path. A reflected clock requires a fresh arrangement and full contact checks. The seeded eight-view replay had no verdict changes. The standard build assembled 57 of 60 histories (three disk refusals in every view), the checked width experiment 60 of 60. All four public controls also assembled in eight translated and scaled views. These are engineering checks. Keep the blind draw separate.

- On the individual placement path isolate both radical-line quadratics exactly and pair by certified centre-line sign. Split the original membership witnesses and discard an irrational circle pair only when no incident boundary survives. Any retained endpoint or ambiguous order refuses. Check the short and long slot volume against rectangle plus disk and keep the exposed intersecting bores refusal.

- For proposed cuts and column corners, two straight portions of one entity and source span with adjacent parameter ranges form a single design side. No angular tolerance is used. Retain the actual bend in every chart and certificate. Replay the 16 two-boss histories in tests/regressions/nominal_walls with the checked width experiment and the 60 seeded histories. Distinct sources remain distinct even at a small angle.

- The default for individual contacts is exactly COLUMN_RELATIVE times local size. Use `--placed --cap-mm 0.001` or `placed_cells_with_cap` with a positive decimal in millimetres to tighten it. Check the ceiling during selection and after physical restoration. Legacy whole-tool translation retains its earlier policy. Replay the scale series and compare the two-flat disk with and without the explicit ceiling.

- [Individual placement](capabilities/material-cells.md) is available offline. The owner accepts declared bends within the local budget. Nine of twelve public histories assemble and pass both directed differences. [Hold the switch](blockers/2026-12-25-material-cell-switch.md) for the angle, tangency, width migration and remaining scale change. The checked 128-bit build is an isolated experiment. An explicit ceiling is available for large parts. No production qualification, laboratory models or IGA admission.

- [Owner decisions](decisions/2026-12-25-ordered-cells.md) freeze individual shape fixes and set the relative column budget to 10⁻⁶. [Ordered cells](capabilities/material-cells.md) assemble all 22 in-scope gestures. The 50 mixed cases and two actual host frame exports passed both directed STEP differences. These are synthetic controls. [Hold the switch](blockers/2026-12-25-material-cell-switch.md) for native width, scale invariance, mixed placement and migration tests. Defer IGA work. Keep the laboratory set private.

- [Local height closure](capabilities/column-height-closure.md) checks both directions on the same side of each wall. On the public decimal input with normalized clocks it removes the opposite-direction obstruction. One contour obstruction remains. Do not infer solver admission. Resume contour closure and global constraints only after the material switch.

- [Recessed openings](capabilities/cavity-supports.md) reuse the extreme ray construction only if no ring or separator survives. Keep the two-pocket case exact and the crossing bore explicitly bounded.

- [Bounded events](capabilities/bounded-events.md) can translate an affine removal relative to a fixed curved stock. Keep both the tool shift and event envelope. The exact path is unchanged.

- [Timeline intake](capabilities/solidcraft-column-timeline.md) uses `snapshot-timeline` with `build_columns` to translate a restricted live history into an exact candidate. Keep 5–10 laboratory histories private. The external review of `a6abaa924` supersedes the contour-only inference. It reports 90/340 complete two-direction matches and 2,590/5,737 incompatible cross-column walls. These are exploratory external observations, not a local qualification.

- [Projected gaps](capabilities/projected-hole-gaps.md) separate openings that overlap along both sketch axes. The two early grid failures pass in the original 50-case generator after ranking planar candidates before P1. Additional counterbores on round stock can still reach the level C cost limit. Keep geometry and IGA admission separate.

- [Smooth stock](capabilities/smooth-stock-collar.md) has an internal polygonal core. [Independent STEP checks](reviews/2026-12-25-overlay/mixed.csv) include four disks and the combined counterbore case. Height knots and partial walls still need field checks.

- [Planar overlay](capabilities/planar-overlay.md) now certifies disjoint curved loops in histories with other crossings. The public combined case and 50 variants pass. The private 300-case review is external exploratory evidence.

- [Public regression replay](reviews/2026-12-25-overlay/README.md) covers both archives and additional combined operations. Judge bounded geometry against a displaced reference. Reserve 5–10 laboratory histories for independent evaluation, including round stock and counterbores. Keep them out of development.

- [Clock normalization](capabilities/column-clocks.md) works on a separate history. Retain the source maps. Fixed-clock alignment remains strict. No owner decision is needed for these optional experiments.

- [Column separators](capabilities/column-separators.md) keep a curved outer chain intact while partitioning distant holes. Coverage and skew gates still apply.

- [Two-corner faces](capabilities/two-corner-columns.md) use paired fans in optional columns. Independent volume checks include overlapping pockets at different depths. No owner decision.

- Bounded mode now checks swept boxes against other curves and returns one certificate per translated tool. Unresolved pairs refuse.

- [External exact replay](results/external-overlay-review.md) passed at `16fd3a5e8` with 42/50 complete and no false solids. The draw is spent. Keep the 200 exploratory cases separate. Keep the seven public regressions separate from private data.

- The optional common weights preserve internal cut clocks. The public development check still finds incompatible ratios between columns. Keep the strong trace method. No weak coupling or mechanical promotion.

- A through slot that disconnects the stock must refuse before export. The overlay checks connectivity across complete column incidence.

- [T3 for #337](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51761325178) passed all ten groups and verification. #330–336 merged as `5fcf025a5` with the tested tree of `71f6fc122`. The combined #359 qualification supersedes the earlier two-stage plan. Exclude the pilot branches.

- [Native column traces](results/native-column-traces/README.md) pass on 299 interfaces
  across 22 bodies with shared trace nodes and element-local lifts. The primary
  load screen missed one stress gate. After refinement all 54 mechanical
  checks passed, but the one-ring marking rule covered one entire coarse grid.
  Next control refinement cost before solver integration.
  No owner decision.

- [Layered replay](reviews/2026-12-24-corpus25/README.md#physical-height-columns)
  completes 21 of 22 layered histories, including raised material and the
  full-width step. The separate chamfer route brings the native union to
  22 of 25 known examples. No default change. No owner decision.
- [22 crossing histories](reviews/2026-12-24-corpus25/crossings.csv) now build
  whole bodies from uncut profiles. Both SolidCraft STEP and independent
  FreeCAD constructions agree on material in the development replay.
  This separate set adds no cases to the 25. Keep D8 and U0.
- Lot 0 rejects five unsafe removals and a previously accepted revision.
  All five are explicit CLI refusal tests after the first qualification failure.
  The separate [overnight T3](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51674436416) passed for #332 at `c4a4df872` only.
- #324 integrated #309–318 at `77871e1d`, the tree qualified by [18/18 suites](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51415877930).
- #326 integrated #319–322 and #325 at `c68d5d9d`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51435671201), [locked policy](capabilities/section-replay.md) covers all six proposals.
- #327 at `cf380df1`: [18/18](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51439087234) on the [validation gate](validation.md). Plain notes and already marked nightly revisions avoid redundant builds.
- #328 at `5a905a00`: [T2 + module checks](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/51444142552), not T3. [Mixed openings](capabilities/section-bridges.md#reentrant-and-oblique-openings-in-separate-chambers): 19/20 A or B, one D8 refusal and a [conforming-view limitation](blockers/2026-12-23-contracting-section-view.md).
- [Hosted T3](validation.md#independent-t3-verdicts) splits ordinary Rust targets across two runners. Both logs, examples and doctests are mandatory; the local command is unchanged.
- P1 can bound curved maps. P3 is polygonal. Next: curved search, then locked hole moves. Keep D8; no waiver requested.
- Preserve the restricted local NURBS edge constructor as P5–P6 porting research; full-complex trace propagation and qualification remain open ([handoff](plans/2026-12-04-hard-problems-handoff.md#prior-parametric-nurbs-edge-prototype-to-preserve-for-p5p6)).
- The 502 inputs and reviewer examples are development only. No reserved draw,
  host permissions, solver admission or default planner switch.

[Previous status and evidence](archive/status-through-2026-12-23.md) are historical.
Keep this page short: replace the active line for a batch; put detailed evidence in the owning contract.
