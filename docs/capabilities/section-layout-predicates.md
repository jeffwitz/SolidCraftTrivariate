# Exact comparisons in a section layout

**Capability.** Preserve the material decision, rejection, chosen layout
and parameter clocks of the column planner while removing repeated
projections and rational reductions. The [column contract](solidcraft-column-timeline.md)
still determines admissibility. No tolerance, regularity condition,
absolute cap, host fuel budget or time allowance changes.

## Predicates and domain

* For a rational homogeneous coordinate X, weight W and query x, compare
  X and xW by clearing positive denominators. A hull can exclude a point
  on an axis only if all coefficients on that axis have the same strict
  sign relative to that point. A zero is inconclusive.
* For a disk with center C and squared radius R, translate homogeneous
  controls to (X − CW, W) once. A common positive integer clears all
  denominators. At t = a/b the de Casteljau recurrence with integer
  factors b − a and a adds a common scale b to each level. The final
  comparison of the squared norm against RW² is therefore unchanged,
  including equality. The planner tests only t in [0,1] and needs a
  nonempty, positive weight net. An invalid net or negative R is an
  error. A negative decision discards no other constraint.
* Project ring nodes and compute the chord turns and angular bearings
  once per face. Preserve the opposite endpoint of each chord, candidate
  enumeration, order of additions and tie rule. The floating point
  angular score still proposes a layout. The existing independent
  rational checks certify the layout.

## Guards

The projective predicate test uses 50 deterministic quadratic curves,
each translated, scaled and rotated by quarter turns. A direct rational
quadratic polynomial supplies the squared distance at the test point.
Check both endpoints, equality, radii squared one part in 2^260 to
either side, a zero-radius hit, and invalid input. Compare homogeneous
signs independently with rational multiplication.

Use the output of the [whole drawing replay](solidcraft-column-timeline.md#whole-drawing-replay)
from the previous revision as a second check. Build both examples in
the candidate checkout and run

```sh
cargo test --locked --lib exact::projective
cargo build --locked --release --example wide_columns --example audit_tangent_columns
python3 tests/regressions/plane_partition/same_plan.py "$PREVIOUS_REVIEW" target/release/examples
```

The check requires identical rational bodies, clocks, intersection
records, transition records, vertex sets, primary refusals and STEP
entities on the saved histories, including the hidden-end variants.
Only the STEP header timestamp is ignored. Every temporary output is
discarded before the next case. This comparison checks preservation.
The independent geometry, host and material checks remain necessary.
