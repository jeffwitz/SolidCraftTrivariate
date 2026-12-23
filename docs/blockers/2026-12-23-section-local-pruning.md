# A local wall list is not a complete layout rule

**Capability experiment, 23 December 2026, `72ddaf03`.** The investigation
is complete. Stop short of making either local rule a production filter.
[Scope and replay](../capabilities/section-relations.md) · [checks](../reviews/2026-12-23-section-relations/README.md).

1. Requiring obstacle-free contact disks loses 102 of the 242 complete
   uniform examples. On `grid-0`, even the midpoint disk between the lower
   openings extends past the stock. The bridge itself fits. A disk is a
   sufficient witness for some local contacts, not a necessary envelope.
2. Keeping every minimum-distance tie recovers every eligible wall pair on
   this development set, but not on the deliberately sought
   [offset control](../../tests/counterexamples/nearest_wall_ring.recipe.json).
   The two nearest incident pairs are at 56.3678266… mm. One is not strictly
   convex. The other is well conditioned (κ₂ ≤ 4) and still cannot close
   the strip, even on the larger site set. At 57.0087713… mm a different
   authored wall admits a full 8-cell layout (κ₂ ≤ 26). No radius or
   distance cutoff follows from this example.

No local rule is required to succeed by itself. Retain all candidates and
order by proximity, or develop a certified global exclusion test. For a
future bounded production search, the owner would need to choose the
fallback and cost policy **before** a heuristic could exclude layouts.
No decision is needed to keep the offline diagnostic. Do not infer D8,
edit equivalence, host selection stability or solver admission.
