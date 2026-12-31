# A material intersection can itself exceed signed 128-bit storage

31 December 2026. Capability. Reproduce in the repository root with

~~~sh
python3 tests/counterexamples/crossing_tangent_webs.py
~~~

A bent web between three annular eyes uses two constrained sketches.
The JSON is an exported history rotated by 17 degrees. The TSV records
the four endpoints of two flanks in one candidate after enforcing
contact with the guide circles. These points are fixed before the
planar subdivision. The checker verifies source addresses, old positions,
membership in the circles and the radius-relative movement bounds.
It intersects the two finite segments with exact rational arithmetic.

Moving a fan hub, shortening stations along a line and changing
homogeneous scales can shorten other control nets. A second search
over shorter rational points on the incident circles also left an
overflow. Neither produced a certifiable body for this history.
For the placement recorded here the intersection itself requires
152 bits in the primitive weight and up to 179 bits in the numerators
in the current nanometre coordinates. Any integral homogeneous
representative of that point is a multiple of the primitive one.
A chart corner in this placement cannot fit. This does not exclude
other placements or a different boundary construction.

Keep a refusal for this candidate. The builder must not round the
material corner, flatten a neighbouring arc or omit a constraint.
A subsequent design could enclose both moving lines **and** their
common clipping point in one local certificate with monotone order,
unchanged occupancy and a single total error bound. An alternative
is a wider persistent representation. That would need an owner
decision on storage, readers and host compatibility. No format
change or additional movement budget is requested for this lot.

## Detect this failure before selecting interior patches

For a fixed proposed placement, reduce the forced homogeneous row
at each transverse turn of a surviving prism rim in both storage
frames. The [screen](../capabilities/solidcraft-column-timeline.md#mandatory-turns-before-layout)
can identify the two flanks in the history above without laying out
the surrounding columns. This also applies when closing the loop
changes the homogeneous gauge and raises one of the straight sides
to degree two. A near-flat curve does not count as a straight side.

A refusal here concerns the proposed rim only. In particular the
unrotated version of the original bent link can have a smaller
primitive point, while complete nets still exceed the budget in
attempted layouts. The point check cannot decide that case. The
storage issue remains open and no input or current study is replaced.
