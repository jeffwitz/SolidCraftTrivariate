# Retain a straight station's uniform grid on edit

**Capability · owner approved 22 December 2026.** The owner accepted option
1 of the [axial replay review](../blockers/2026-12-22-station-axial-replay.md).
This extends [U0-S](2026-12-22-station-solids.md) under
[U0-E](2026-12-21-deform-before-repartition.md). A new optimum is not proof
that an existing regular grid must change. The optional design input
[`retained_axial_spans`](../capabilities/station-recipes.md#retained-axial-spans)
allows recipe-only reconstruction when the automatic uniform grid would
otherwise differ. It is not inferred from a loaded body. No new family,
schema, tolerance, fallback, host edit semantics or solver admission.

Require the verified old count, all previous ownership, joins, knots and
factorization, and fresh closed-span and material checks. Reject changes
that cannot be certified in the same grid. Omit a redundant override on
commit, reject it on read. This does not revise any earlier edit result,
turn a refusal into a reported historical success or authorize U0 retirement.
