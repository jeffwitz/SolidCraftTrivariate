# Section layout search (P2)

**Capability, explicit comparison only.** `section_patches::search::plan_section`
consumes an audited sketch: simple integer polygons and disjoint, strictly
internal through removals, no curved spans, shift, blind cut, addition or
guide. A canonical oriented stock side sets a similarity frame for unseamed
polygons. Project by dot and cross, divide both coordinates by their common
integer content and retain the inverse rational affine map. Require a
nonzero side and primitive planar extent within the existing planner range.
Rank in this frame at the actual physical aspect ratio; restore only the
selected bodies to world space. Changing only the serialization start preserves the
search coordinates when oriented wall identities travel with their spans.
Storage limits apply to all nets. No new recipe, default, plugin or solver.

## Candidates, not constructors

* Try all original L1 variants. Repeat them with a different hole separator.
  The two groups cannot be separated by opportunistically seeding more rays.
  Intersect the separating line with every physical polygon and previous cut;
  include collinear endpoints. Test the open intervals in exact material.
  Use the outline and installed cuts to find current chambers; each hole
  must have exactly one owner. Only install a chord if the number of opposing
  hole pairs still sharing a chamber strictly decreases. Stop at zero,
  including the case in which previous cuts already did the work. The
  bounding-box proposal itself may still fail. The old call retains its rays.
* Deduplicate identical arrangements. Run the common L1 `attempt` on every
  distinct proposal. Exact oriented half-edge cancellation and strict regular
  charts, not ray sampling, establish material. Require structure and exact
  native traces. Preserve authored endpoints and wall labels; internal cuts
  have no design owner. There is no triangulation or alternate closer here.
* Before search, reserve convex outer corners by the existing [D8 rule](planner-corner-supports.md)
  in the intrinsic frame. Multiply the primitive XY support lattice by 32
  to make all offered dyadic endpoints and chord midpoints representable.
  The orthogonal exemption is unchanged. Check every control against the
  quarter-side distances, both before and after [P1](section-refinement.md).
  This is **not** a certificate for a particular subsequent treatment.
* A further six trial slots move automatic splits even after a success.
  Interleave the winner with up to two closed arrangements denied by the
  reserve filter (or first arrangements if neither exists). Move the
  whole row of free stock junctions, all individually suggested sites,
  or one such site. Rank local positions from 2/12 through 10/12 on their
  own authored wall by the worst incident squared-length sum over absolute
  determinant. Reject endpoint or sibling collisions. Rebuild and certify;
  the local score is never a certificate. No coordinate or runtime cutoff.

## Verdict

Keep A and B together, C last; minimize final spans, parent count, certified
integer ceilings of volume and angular condition, then generation order.
Retain the strict A-before-B comparator and every trial result. Return
initial and refined native bodies, refinement and warning details, winning
trial and completion of the declared search. A slide budget stop is not a
failed proof of a winning body. No claim of global optimality. No saved
choice or automatic repartition of an existing body (P4 is separate).

An input or unsupported-class error is distinct from a failed proposal.
`NoPlan` returns only trial evidence, with `BudgetReached` or `Exhausted`.
Separate `Reserve`, explicit P1 violations, cost or grid exhaustion from
construction or proof errors. Failure to close does not prove that the
physical sketch is impossible. Do not equate P1 without D8 with this
stricter admission policy. [Exposed diagnostic](../reviews/2026-12-23-section-search/README.md).

## Cyclic polygonal inputs

For unseamed polygons the first serialized vertex is not a design choice.
Keep winding, feature order, the directed side identifiers and each span's
metadata together. Compare outer sides by decreasing squared length. For
an incoming side, start the stock at its end, using the outgoing side for
projection. Group by length and skip projections outside the existing
primitive planner range. Among equally long feasible sides compare the full
stock cycle, then the opening cycles in operation order, using exact dot
and cross coordinates relative to the incoming side. Start each comparison
of an opening at its lexicographically least projected vertex; rotate its
spans together to a fixed successor for construction. Only ties of the full
geometric key use the stable incoming wall id. A positive planar similarity
scales both coordinates by the same positive factor, preserving their order.

This controls both the generators and the D8 analysis before any candidate
is evaluated. It does not choose whichever frame has the weakest reserve.
No change to the quarter-side rule, exemption or two capacity checks. Leave
authored NURBS seams and corner profiles alone. No reversal, relabeling or
permutation of the design history is promised. No new tolerance or change
to the original `regular_section` call.

`cargo test --profile iter --locked --offline --test section_bridges`:
the two cyclic regressions at `d2742f02` exercise every start of a rectangle
and of a symmetric square, with rotated openings and transformed copies.
Require identical complete trials, tie choices, stop status, coarse and final
bodies. The near-margin case previously changed from A to C. Generated
controls and independent corpus results are separate from these two tests.

## Physical ranking before storage

For the positive similarity taking the intrinsic section to the input XY,
let `s² = det(frame) > 0`. Its columns are orthogonal with equal length `s`.
The intrinsic prism has height one. For a physical height `h`, reduce
`h² / s² = n/d` to positive integers. Multiply the intrinsic planar Gram
block (and its oriented area) by `d`, and the squared axial length by `n`.
This is the physical Gram matrix up to a common positive factor. All grid
choices and closed-span bounds thus use the physical metric, including for
oblique axes. The angle test and D8 checks remain in the intrinsic plane.
No square roots, new tolerances or changes to the trilinear P1 class.

Keep the original local lattice and homogeneous storage limits. Avoid an
additional conversion of every trial to world `i64` controls. Restore only
the winner, using the full homogeneous affine map and physical height, then
validate the actual nets and recheck the final volume ceiling at unit metric
scale in world coordinates. A mismatch or inability to store either net is
`Refusal::Persistence`, not a vote for another layout. The direct P1-only
call still lifts first and checks the physical bodies with unit scale.

### Development checks

* On `20021714`, `section_census P3` over the 500 exposed cases plus the two
  witnesses: shift each stock cycle once and every hole cycle by a nonzero
  offset with its directed ids. Require exactly the same adapter output.
  Separately apply `(3x−4y−71, 4x+3y+29, 5z)` to the original. The independent
  `scripts/experiments/section_census/motion_audit.py` confirms both networks
  up to one homogeneous scale per parent and all 19 fields on 502/502.
  `search.audit` checks wall coverage, moments, grids and spectral bounds;
  the bridge oracle still finds the same 3,484 development subsets. This
  does not assert invariance for *all* permutations or arbitrary motions.
* Recompare individual trial diagnostics for the ten old divergences. The
  nine single losses in the margin family and both slide losses on the same
  three-hole cluster retain their original scores after the transformation.
  This diagnostic is separate from the 19 summary fields. The prior P3
  failure remains a failure on its original revision.
* Excluding the two witnesses: 425 A, 75 B, 5,039 parents, 5,183 initial and
  5,236 final spans. Compared with `5c13cf4e` (before the canonical start and
  metric changes), the selected network differs only on `skew-32`: a different
  tied bridge, still A, seven parents and seven spans, both ceilings ten.
  Never rewrite a saved realization based on a new tie order.
* `9bae3a9b` adds tests for motion of the full trial vector and an unstorable
  winning height. `cargo test --profile iter --locked --offline --test
  regular_sections --test section_bridges --test section_refinement --test
  section_search`: 29 active passed, one ignored. No held-out result or T3.

## Reuse inside a single search

Polygonal P2/P3 only. A map and its local proof are functions of **all**
ordered, oriented homogeneous side nets, including weights, multiplicities
and interior controls. Reuse an identical local result (including a failed
chart) across proposals in that search only. Do not equate rotated, reversed
or differently parameterized cycles, even if they bound the same material.
The cache is fresh on entry and dropped on return. It is not keyed by ids.

For `n` boundary half-edges, substitute slots `0..n` for their labels before
calling the same chart planner, starting the synthetic edge counter at `n`.
Their temporary twin labels therefore start at `2n`. In a new arrangement,
slot `i` maps back to `face.cycle[i]` and a synthetic label `2n+k` becomes
`2*next_edge+k`. This preserves twin parity and every parameter interval.
No adjacency, source ownership, volumetric proof, grade, support check or
interface is transferred. A missing slot is a refusal. Cache admission
counts the side and map nets against the common control budget; saturation
stops insertion, not planning. No tolerance, ordering, search limit or
regularity change. The original L1 entry point does not use this cache.

Check the local relabeling, alternative nets on identical endpoints, cyclic
order, capacity and inconsistent incidence with the library tests. The
[exposed profile](../plans/2026-12-23-section-reuse.md) compares complete
trial and native outputs, not just cost. No solver or edit claim.

### Development evidence for local reuse

[Protocol](../plans/2026-12-23-section-reuse.md) fixed at `2441f8a9`.
Same release runner (`rustc 1.99.1`, Linux x86-64) for `9bae3a9b` and the
source tree of `73eb82ea`, already parsed inputs, one warmup, three pairs
AB, BA, AB per entry. Process CPU in seconds, medians, no trimming. The
first two rows are witnesses, not part of the 500-case development census.

| Input | Without reuse | With reuse |
|---|---:|---:|
| `plate` | 3.6519 | 2.2842 |
| `offset` | 3.1564 | 2.6255 |
| `skew-22` | 2.6575 | 1.9039 |
| `margin-29` | 2.6357 | 2.1174 |
| `cluster-7` | 6.8890 | 3.5180 |
| `cluster-22` | 9.0031 | 6.5065 |
| `cluster-37` | 6.4476 | 3.5516 |
| `grid-2` | 5.5630 | 3.9756 |
| `row-24` | 2.5508 | 1.4777 |
| `slit-28` | 2.2981 | 1.3282 |
| `notch-11` | 1.4724 | 1.0255 |
| Sum of case medians | 46.3256 | 30.3139 |

The sum fell by 34.56% on these 11 inputs only. Across all **502**
exposed jobs (25,559 trials in one pass), compare full runner output byte
for byte: before reuse, with reuse, and with reuse after a cyclic change
of stock and hole starts carrying their ids. No differences. Compare both
native networks to the audited census. The output includes complete trial
diagnostics (including refusals), strict and selected indices, refinement
report and stop state. This is separate from the oblique test above.
Of the 500 development inputs, 302 reached a budget. A certified choice
is not an optimality claim. Neither CPU result nor identity establishes
host latency, performance elsewhere or a solver result.

Library (`--profile iter`): 528 passed, five ignored. Release integration
(`regular_sections`, `section_bridges`, `section_refinement`, `section_search`):
29 passed, one ignored. No change of dispatch or held-out data.

### Independent interchange readback

The 502 selected native bodies measured at `20021714` were input to the
separate typed overflow fix `5281264a` (#315). The offline exporter audited
both design edges and the conforming view. Open Cascade read all 502 in
each view. Maximum absolute volume discrepancy against exact recipe moments:
2.33e-10 and 4.66e-10 mm³ respectively, maximum absolute centroid component
error below 8.53e-14 mm. These are checks of exports of the **originals**,
not of all edited documents, not host delivery or general approximation bounds.
The old P2 study has a different denominator (485 admitted, 17 refused).
Neither test silently converts a construction refusal into a STEP pass.

## Retaining a selection

A successful result also carries an [in-memory realization](section-replay.md)
for explicit locked-grid edits. It is not part of the interchange format,
a permission to migrate existing models or a second layout algorithm.

## Exact origin fallback for oversized lattices

**Capability / polygonal only.** For `plan_section` and `plan_with_bridges`,
try the full ordered set of side-based frames first. Only if **none** fits
`choose_scale`, try the same ordered set with a translated origin. For each
axis, subtract the floor of the midpoint of the extreme primitive integer
coordinates across all stock and aperture controls, and move the inverse
frame's origin to the old image of that point. A zero is already in the
point set. For diameter `d`, any integer translation must have maximum
absolute coordinate at least `ceil(d / 2)`; the chosen shift attains it.
The two axes are independent. There is no new axis, coefficient scale,
rounding of a point, relaxation of 4,096 or retry on a failed layout.

This runs **before** D8, exactly once per intake. Distances, wall identity,
physical aspect and quality policy are unchanged. Retain the extent refusal
when no such frame fits; all ordinary atomic proof and storage refusals
still apply. No new tolerance, curved intake, default or solver admission.

At `a9aeaee9`, `cargo test --profile iter --offline --locked --test
section_bridges -- lattice::` passed three tests: 50 distinct seeded
parallelograms needing recentring, cyclic starts and oblique scaled and
translated copies, an oversized negative and a perforated pentagon. On the
20 exposed external oblique jobs (23 December review), 16 former successes
kept the **entire** P3 probe; four previous extent errors became 2 A and 2 B
(8 A, 12 B total). Independent census audit, cyclic start and transformed
nets plus summary fields checked on all 20. No held-out or rate claim.
