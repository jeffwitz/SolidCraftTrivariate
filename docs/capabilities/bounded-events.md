# Capability · Bounded irrational trim events

Call `columns::bounded_columns` explicitly. It returns one certificate per
translated operation, in input order. The single-certificate compatibility
API `bounded_layered_section` refuses multiple translations. The exact entry point
keeps refusing nonrational intersections. Return the native body together
with its translation certificates. Only an empty certificate list
denotes exact construction on the quantized input. The diagnostic example
accepts `--bounded` and prints the operation, displacement in mm, event
count and squared Euclidean bound in mm². Keep this evidence with the
diagnostic STEP. No change to production persistence, replay or the solver.

## Admitted class and proof

Moving removals have simple positive-weight rational contours. For each
profile seek a common normal translation against the fixed affine loops making
the transverse quadratic events rational while preserving all source
clocks. Try rational parameters in increasing denominator order up to
1024. This is a search limit. All predicates and the comparison with
`APPROX²` use rational arithmetic.

For an affine removal on curved stock, work in the tool frame. Certify the
opposite motion of the stock against all of that tool's edges, then move
only the tool in world coordinates. The two signed numerators and edge
projections are identical under this change of frame. The original
restricted stock hull already contains the world-space event path.
The full displacement bounds the moving tool away from trims, and the same
diameter bound covers both endpoints at the trim. Keep the stock fixed.
Require strict swept separation from every other operation, including
affine ones. Refuse tangency, ambiguous motion and uncertain separation.
Exercise two public profiles and 50 seeded placements with quarter turns,
rescaling and variable height. Preserve the regularity and analysis gates.

For a moving curved tool and any other non-affine contour, require strictly
disjoint swept control boxes for every span pair. Include the original
and final controls on both sides. Positive weights bound each span by
its control hull. Rigid translation keeps the entire sweep inside this
box, including when both profiles move. Check the original nets before
applying any shifts. Refuse an unresolved pair, including contact.
The global displacement envelope is the maximum of the individual bounds.

For every fixed affine edge and moving span over the entire translation:

- Exclude contact by disjoint swept control boxes or a strict common
  half-plane, or require opposite endpoint signs on a quadratic with
  both signs preserved. This gives one simple root throughout.
- Enclose the two extreme roots by exact bisection. The signed numerator
  is affine in the motion, so every intermediate root stays in the joint
  parameter enclosure. Require the projected hull strictly inside the
  finite edge. A simple moving profile under rigid translation cannot
  change the order of its distinct crossings without a collision.
- Restrict both extreme nets to this enclosure. Positive weights place
  the swept trim tails in their joint convex hull. Its diameter bounds
  both tails and motion of the fixed-edge endpoint. Untrimmed points
  move by at most the translation length. Extrusion preserves the bound
  at every fixed height. Take the maximum over all events and the shift.

Refuse unresolved contacts, unsupported pairs, exhausted search or failed
native checks. The usual [overlay](planar-overlay.md), regularity, storage,
coverage and interface proofs apply to the translated history. This does
not certify equality of material to the ideal B-rep, a volume tolerance,
IGA admissibility or analysis error. Scaling may require a different
rational shift under the same absolute mm limit.

## Checks

```sh
cargo test --profile iter --offline --locked --test bounded_events
cargo build --profile iter --offline --locked --example layered_section
python3 scripts/check_bounded_opening.py target/iter/examples/layered_section /tmp/bounded-check
```

Use a FreeCAD Python environment and SolidCraft CLI. The 50 seeded tests
compare with independent circular-segment measures, including translated,
rotated and scaled placements. Check atomic contacts and the exact mode.
The public examples in `tests/regressions/external_overlay` are transcribed
from the external review archive, independent of the private draws.
An additional 50 seeded two-motion cases check the cut area with the
two certified translations, and a touching pair must refuse.
The STEP comparison records differences against the original SolidCraft
body and separately requires agreement with a FreeCAD construction using
the certified displacement. Never count bounded results as exact.
