# Section layout search (P2)

**Capability, explicit comparison only.** `section_patches::search::plan_section`
consumes an audited sketch: simple integer polygons and disjoint, strictly
internal through removals, no curved spans, shift, blind cut, addition or
guide. The first oriented side sets a similarity frame. Project by dot and
cross, divide the two coordinates by their common integer content and retain
the inverse rational affine map. Require a nonzero side and primitive planar
extent within the existing planner range. Generate in this frame, then restore
world coordinates and actual height for volume decisions. A transformed
stock with the same authored ordering has the same search coordinates.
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
