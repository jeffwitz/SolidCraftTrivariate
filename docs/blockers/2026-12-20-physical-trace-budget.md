# Do not impose C¹ at every fitted L0 macro interface

[Protocol](../results/physical-trace-budget-protocol.md) ·
[scope and witnesses](../results/physical-trace-budget.md). This is an
analysis-space obstruction, **not** a rejection of either CAD partition.

* Equal normal slopes only at the Q2 trace nodes miss independent
  constraints. Two regular boxes already yield a jump of 0.1 between
  nodes while all nine nodal jumps vanish.
* Requiring equality everywhere entails at least the quarter-grid rows.
  For both layouts at most 2,116 global scalar modes survive, before
  prescribing any displacement. With non-plug nodal values fixed, internal
  plug joins alone force zero independent changes in the plug. More
  constraints cannot restore these modes. This is specific to the lifted
  fitted quadratic starting space; not a no-go result for C¹ IGA.
* Rebuilding the gradient stencils after a split can lose a coarse mode.
  Exact Bézier subdivision alone does not establish nesting of that scheme.

Keep the diagnostic. A constructive axial subspace leaves nontrivial local
freedom, but neither adding it to the full C⁰ trial space nor solving only
on its bubble functions yields a complete selectively smooth solution.
The [earlier dimension obstruction](2026-12-20-fitted-thb-dimension.md)
and all local stress failures stand.

**Owner choice before hierarchy work:** design a full space that only
smooths eligible joins, preserving local modes, boundary masks and a
transferable affine correction; or first compare unrefined C⁰ H/A under
both loads with fresh references near the blind lip. Leave immersion,
production geometry and the article untouched.
