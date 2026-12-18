# Mixed fillets and chamfers from a triangular sketch fan

**Capability · experimental.** Generate the treated section **before** the
volume partition. `mixed_sweep::direct::extrude_corners` accepts a strictly
convex CCW polygon in a right-handed orthonormal sketch frame, a nonempty
slice of `(vertex, EdgeOperation)`, positive extrusion depth and a prism
budget. The selected longitudinal edges must be distinct. Fillets require
right angles; two-setback chamfers may also cut oblique convex corners.
Distances in mm are measured along the incoming and outgoing original sides,
in that order. Each touched side must have rational length. All calculations
are exact on quantized inputs. No approximation or matching tolerance.

![Two rounds and two different bevels on the same extrusion](figures/mixed-corner-prisms.svg)

`CornerFan.spline` is one extracted volume with `n + m` prisms for `n`
vertices and `m` treatments. `CornerFan.rim` maps each outer patch back to
its original side (initial vertex) or to a treated vertex and operation.
The batch follows sketch order from vertex zero, independent of request
order. The older `extrude_corner` preserves its single right-angle contract,
local centre and cyclic numbering, with the selected treatment first.

![Original one-corner constructions](figures/triangular-sections.svg)

## Layout and coverage

At each selected vertex P replace P by the contact points A then B.
Use the **original** adjacent sides. Require the total consumed fraction on
each side to be strictly below one, including the wraparound side. A surviving
straight patch is essential for the common homogeneous trace below. Check
strict convexity of both original and clipped chord polygons. The arithmetic
mean H of all clipped vertices is rational and strictly interior. Check the
interior predicates explicitly. The legacy call instead takes H = A + B − P.

Joining H to the clipped vertices covers the chord polygon without overlap.
For a fillet, replace only the outer chord AB of that triangle by the arc
of centre O = A + B − P. The added circular segment lies inside triangle
APB, on the removed side of AB. These corner triangles are interior-disjoint:
for any one chord all other corner triangles are on its retained side by
convexity and the strict side clearance. Thus distinct cuts cannot introduce
a second covering. The same straight extrusion of every sector preserves
this partition. Chamfers retain their chords.

## Regular rational triangle with a free fan point

Use u,v ≥ 0, u+v ≤ 1 and a **positively oriented** basis A−O, B−O at O.
The fillet is a right-angle round, so the two basis vectors have equal
length and are perpendicular. Write H = O + c(A−O) + d(B−O). The two
original side half-planes and the retained chord half-plane give c < 1,
d < 1 and c+d < 1. In these coordinates the map is

    W = 1 + v²
    X = [c(1−u−v) + u(1+v)] / W
    Y = [d(1−u−v) + v(1+u+v)] / W.

For H = O this is the original chart. Equivalently, relative to the
old formula evaluated with the rays A−H and B−H, add `2uv(H−O)` to the
physical homogeneous numerator. It vanishes on both rays. At u+v=1 we
obtain `((1−v²),2v)/W`, exactly the quarter circle, with the original
side directions as end tangents. The HA ray is affine and the HB ray has
parameter `v(1+v)/W`, strictly increasing from zero to one.

For fixed v the Jacobian determinant times W³ is affine in u: the map
is affine in u and its u derivative independent of u. On u=0 this product is

    (1+2v−v²) [(1−c−d) + v(1−d+c)].

The bracket interpolates between `1−c−d` and `2(1−d)`, both positive.
On u=1−v it is

    2 [1+v+v²−v³ − c(1−v²) − 2vd].

For nonnegative a=1−v², b=2v, `ac+bd < max(a,b)` follows by writing
`ac+bd = (a−b)c + b(c+d)` when a≥b, or by interchanging a,b and c,d.
Subtracting a from `1+v+v²−v³` leaves `v(1+2v−v²)`, subtracting b leaves
`(1−v)(1+v²)`. Both are nonnegative on [0,1], so the determinant is
strictly positive even at the endpoints. This proof includes hubs outside
the circle. Positive orientation and the simple boundary give degree one
on the curved triangle's interior; no face collapses at H.

In coordinates on the incoming and outgoing rays of the **next straight
sector**, take `(X,Y)=(u(1+u),v)/(1+u²)`. Its incoming homogeneous trace
matches the nonuniform HB trace. Its outgoing trace is affine, the outer
edge satisfies X+Y=1, and its determinant is `(1+2u−u²)/(1+u²)³ > 0`.
Every other straight sector, including a bevel, is affine. The world-frame
volume determinant multiplies each section determinant by the corresponding
positive oriented basis determinant and positive extrusion depth.

## Extraction, refusals and analysis limits

Represent these polynomials in triangular Bernstein degree three and use
cubic depth by linear precision. All weights are positive. Homogeneous
radial traces agree coefficient by coefficient, including the last-to-first
seam. [Extraction](post-uspline.md) identifies their coefficients. This
all-prism fan is the C⁰ limiting case. Exact arc tangency is **not** a C¹
field across internal radial faces. A regular map does not prove stress
accuracy, conditioning or quadrature quality. No mechanical qualification,
rolling-ball rail, end-cap treatment, concave corner, arbitrary Boolean
intersection, host edit or rail-layer adapter is implied.

Refuse invalid frame, winding, index, nonpositive length, unsupported angle,
irrational side length, exhausted or overlapping setbacks, duplicate vertex,
empty batch, incompatible fan centre, failed extraction or insufficient
budget. The sketch and request are borrowed and unchanged on refusal.

Require 50 seeded simultaneous batches plus rotated, translated, rescaled
copies with reversed request order. Also check the earlier single-corner
set, an all-round polygon, oblique chamfers, adjacent treatments, narrow
remaining sides, wraparound collisions and invalid inputs. Independent
multinomial tests check the implicit circle at seven distinct rational
parameters (cleared degree ≤ 6), end tangents, lines, depth and both copies
of every homogeneous radial coefficient and extraction row.

```sh
cargo run --locked --offline --profile iter --example triangular_sections > docs/capabilities/figures/triangular-sections.svg
cargo run --locked --offline --profile iter --example triangular_sections -- --mixed > docs/capabilities/figures/mixed-corner-prisms.svg
cargo test --locked --offline --profile iter --test mixed_sweep sectors -- --include-ignored
```
