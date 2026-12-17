# Extruding an exact triangular corner sector

**Capability · experimental.** Use mixed_sweep::direct::extrude_corner
on one strictly convex counterclockwise polygon in a right-handed
orthonormal sketch frame. Supply the selected vertex, positive extrusion
length along the normal, the existing EdgeOperation and an element budget.
The selected longitudinal edge must meet a right angle in the section.
A chamfer takes two independent setbacks, incoming first, outgoing second.
A fillet takes one radius. All input lengths are rational millimetres.

![Exact sections of an extruded pentagon with one quarter-round or asymmetric bevel](figures/triangular-sections.svg)

The diagram samples the extracted homogeneous control nets halfway through
an 8 mm extrusion. Both variants use the same 14 by 9 mm pentagonal sketch.
Dark spokes delimit real prisms. Thin coordinate lines add no cells.

## Shape and partition

Call the selected vertex P and the two setback points A,B in traversal
order. Put O = A + B − P. Check that the input and chord polygons are
strictly convex with O strictly inside both. The fan from O over the
retained chords covers the clipped polygon exactly once. For a round,
replace only the chord AB by the quarter circle. The added circular segment
lies inside the original corner triangle. Extrude along the frame normal.
An n-gon uses n+1 triangular prisms. The layout is generated directly
from the sketch. No solid or mechanical approximation is an input.

Use triangle parameters u,v ≥ 0, u+v ≤ 1 and coordinates X,Y along A−O,
B−O. A straight fan sector uses X=u and Y=v. In the round sector set

    W = 1 + v²
    X = u(1+v) / W
    Y = v(1+u+v) / W

At u+v=1 this gives ((1−v²),2v)/W and hence an exact quarter circle.
Its end tangents agree with the straight sides. The boundary rays run
monotonically from O to A and B. The determinant in these coordinates is

    ((1+v)(1+2v−v²) + u(1+v²)) / W³ > 0.

The following sector shares the nonuniform O to B trace. Take its local
incoming and outgoing directions as axes and use

    (X,Y) = (u(1+u),v)/(1+u²).

Its determinant is (1+2u−u²)/(1+u²)³ > 0, and the outer side has X+Y=1.
Both maps have simple one-to-one boundaries and positive determinant
throughout, so their interior mapping degree is one. The extrusion
multiplies each determinant by the positive oriented sector area factor
and extrusion length. No face collapses at the fan vertex.

## What continuity means here

The sector polynomials are stored directly in total degree three using
the barycentric Bernstein moments of u, v, uv and v². Depth is cubic by
linear precision. All radial traces agree in homogeneous coordinates.
[The extraction](post-uspline.md) identifies their coefficients. This
all-prism fan is the C⁰ limiting case of the layout. Smoothness of the
**exterior arc** does not imply a C¹ spline basis through the fan.
For smoother regular boxes see the [two-cut example](direct-uspline.md).
No mechanical solve, modification of the host or merging of multiple
corner treatments is qualified here.

## Refusals and checks

Refuse an invalid frame, winding, index, nonpositive length, non-right
corner, irrational side length, exhausted setback, incompatible fan
centre, failed extraction or insufficient budget. Exact on quantized
inputs, with no new tolerance. The function borrows the sketch unchanged.

The independent multinomial tests evaluate the conic or setback equation,
depth, endpoints and both copies of every homogeneous radial coefficient.
Examples cover triangles, rectangles and pentagons. Fifty seeded shapes
are exercised with both treatments, cyclic vertex numbering, varied
depth, translations, axis permutations and rescaling.

```sh
cargo run --locked --release --example triangular_sections > docs/capabilities/figures/triangular-sections.svg
cargo test --locked --release --test mixed_sweep sectors -- --include-ignored
```
