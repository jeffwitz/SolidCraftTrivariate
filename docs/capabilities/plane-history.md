# Capability · Read a SolidCraft history as plane loops and heights

Kind: Capability. Code: `src/plane_history/`. Tests: `tests/plane_history.rs`.

`PlaneHistory::read` turns the `timeline.add` history of one body into an
ordered list: add or remove the inside of these loops, between these two
heights. It computes no intersection and no Boolean. `material_at` then
answers for any point that is clear of every curve and height that matters.

## Admitted class

- One `new_body`, then `join` and `cut`.
- Boxes, vertical cylinders, and positive extrusions of all the profiles of a
  sketch on XY or on a plane parallel to it. Sketches hold lines, arcs and
  circles.
- Lengths are evaluated numbers in millimetres.

Any other command, feature, field or expression answers `Unsupported`. The
reader never skips a field that it does not know, since it may change the
shape.

## Profiles

The loops of one operation must be simple, disjoint and not nested. The proof
is `curved_skeleton::disjoint_boundaries`, which also serves the rounded
sections. It works on the vertices of the sketch. An end that a subdivision
makes is never a vertex: two diagonals that cross at their exact middle share
such an end, and still cross.

`ProfileNotCertified` means that this proof was not completed. It does not say
that the loops cross: the proof has a budget of 64 spans for each loop, and
its message is passed on. A longer contour is therefore not read yet.
Lines and arcs tangent at a vertex of one loop are read.

## Tolerance

The tolerance of a curve is `ROUNDED_PLANAR_RELATIVE` times its radius or its
length. The two radii of a saved arc may differ by half of it. Decisions are
signs of integers.

`maximum_tolerance_mm` is twice the largest tolerance. The worst point adds
three amounts: one tolerance across the arc, half of one for an end that
misses the circle, and one past this end. That is `√(1.5² + 1²) ≈ 1.803`
tolerances.

## Qualification

The capability suite includes at least 50 seeded admitted histories, generated
across box grids, circular tubes and half-ring sketch extrusions. Every named
fixture and each generated history is checked after translation, the four
in-plane quarter-turns (including the planar axis swap), and uniform scales of
`10^-6` and `10^6`. The tests compare definite inside and outside material
probes before and after each transform.

Near-miss refusals cover crossed or touching loops, nested profiles, repeated
curves, malformed and open loops, unsupported fields, and points on or within
the declared curve tolerance. Full T3 qualification remains separate from the
routine test run and must include the complete seeded set.
