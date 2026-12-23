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

## Retaining a selection

A successful result also carries an [in-memory realization](section-replay.md)
for explicit locked-grid edits. It is not part of the interchange format,
a permission to migrate existing models or a second layout algorithm.
