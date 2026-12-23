# Contact relations in polygonal sections (offline prototype)

Kind: Capability experiment, **not** a production planner, qualification or
statistical claim. Based on `931df713`. No changes to design recipes, formats,
saved selections, edge preparation, D4/D8, analysis admission or validation.

## Question and development protocol

Can local contact events suggest **whole authored walls** for good passages?
Can these proposals be combined without blocking completion of the part?
Separate discovery, local eligibility, joint layout and a native reconstruction.
For diagnostic comparisons, keep the full enumeration even when the first
suggestion works. Never train a rule on the misses or hide empty results.

- Use existing `sketch_layer_partition_v1` straight, positive vertical
  extrusion, no guides, booleans, shift, explicit strategy or patch policy.
  Simple CCW stock (3–8 sides, possibly concave), 2–4 pairwise strictly
  separated internal CCW triangular or quadrilateral strictly convex through
  cuts. No straight vertices. Integer mm, absolute coordinates and height
  at most 1024. Input outside this contract is an error, not an empty plan.
- The first list uses two tip contacts with switching incident sides at
  opposite ends of their common interval; a perpendicular strictly interior
  foot with both sides of the opposing strict tip; or parallel opposed walls
  with positive tangential overlap. Retain ties. Require empty witness disks
  against stock and other cuts. This list is a hypothesis, **not** a filter
  on what may be built. Compare against *all* pairs of whole cut sides.
- Reverse both source sides to form a material quad. Require strict convexity,
  no contact with a third cut or the stock boundary, and closed-prism
  spectral condition within `SHARED_MAX_KAPPA` (including axial stretch).
- For h cuts, try connected trees or connected simple unicyclic graphs with
  one bridge per linked pair and no wall reused. Cancel opposed sides. Require
  one positive joint contour and, for one cycle, one negative quadrilateral
  that can be filled. Pair the positive contour cyclically to stock, retaining
  every corner and splitting each stock side uniformly into 1–4 intervals.
  All quads must pass the same closed-span test. No other decomposition is
  searched. Prefer fewer cells then smaller integer ceiling on worst κ₂.
  Record ties and distinguish full placement counts from bridge-set counts.
- Check the independent enumeration by comparing feasible bridge sets,
  placement counts and best scores; check area, exact edge cancellation,
  coverage of source walls, native structure, interfaces and reopening on the
  selected layout. A missed layout remains a miss. No layout is not a proof
  of geometric impossibility. No NURBS parent merging, treatment readiness,
  mechanical or edit-equivalence claim.

Development data only: `scripts/experiments/section_relations/cases.py`,
50 distinct inputs per family plus transformed copies (not extra draws).
The earlier two-triangle plate is a separate named check. Keep negative
controls, blocked and ambiguous pairs, poor maps and unsuccessful completions.
No use of reserved studies, comparison of run times or extrapolation to
new shapes. A generalization claim would need an independent frozen study.
