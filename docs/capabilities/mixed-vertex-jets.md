# Physical vertex jets on mixed spline volumes

**Capability · experimental modeler.** Build a local control space from the
exact [cubic extraction](post-uspline.md) of a [mixed sweep](direct-uspline.md)
or a [triangular fan](triangular-edge.md). Keep the U-spline as the reference
geometry. The additional controls describe a map from that solid to a new
configuration. They support non-affine edits on both sides of every regular
internal face, including rectangular prism sides. No edit is automatically
accepted as a new solid. No document, solver or host change.

## What becomes smoother?

| Object | Property |
|---|---|
| Extracted homogeneous cubic rows | Original C⁰, C¹ and C² orders, unchanged |
| Reference solid | Same quantized or enclosed construction, including original external creases |
| New control functions | Physical two-jets agree on each regular internal face |
| Edited solid | Injectivity and regularity need a new proof |
| Analysis | No stiffness, conditioning, convergence or stress qualification |

The term **physical** uses coordinates in the *reference* volume. Two charts
can cross a face at different speeds and with different shear. Matching the
parameter derivatives of a displacement on those charts is the wrong test.
Here every scalar control has the same value, gradient and Hessian in
physical coordinates across the interface. Any linear combination inherits
these matching derivatives. This does not turn the cubic chart transition
itself into a C² knot. The extra basis is rational and generally higher
degree in chart parameters. The reference net remains necessary.

## Construction

1. Obtain the matching working partition and equal oriented homogeneous
   traces from the existing extraction. Recheck all sixteen four-vectors
   exactly for each declared face. Identify only the corresponding corners
   by incidence. Cells with coincident coordinates alone share no control.
   An end of a triangular prism is exterior. Its three rectangular sides
   include the reversed tip orientation.
2. Assign one quadratic polynomial in physical space per vertex. A vertex
   star consists of the incident cells connected through those faces.
   Enclose their rational Bézier controls after division by their positive
   weights. For min corner m and widths h, take the tetrahedron with
   vertices m and m + 3 h_i e_i. Its barycentric coordinates are
   (x_i − m_i)/(3 h_i) and their complement to one. The box is contained
   by construction. The ten quadratic Bernstein functions are nonnegative,
   sum to one and span all quadratics. Their identity controls are the
   four corners and six pairwise midpoints. Rotation can change this
   auxiliary basis, while the polynomial space is invariant.
3. Blend the vertex polynomials inside a cell using the rules below.
   At most eight stars contribute on a box, six on a prism. Unlike the
   [earlier transverse bilinear basis](mixed-sweep.md), a control cannot
   propagate past one vertex star. At a regular vertex the weight of its
   own polynomial is one, with vanishing first and second derivatives.
   The other stars have zero two-jets there. Thus the ten data of a
   physical quadratic can be prescribed independently at regular vertices.
   The value and both derivatives of any common quadratic are reproduced.
   The latter follows simply by setting *every* local polynomial to it.

### Edge, face and cell blends

In each blend normalize positive reciprocal weights to sum to one.
At a zero distance take the incident limit described below.

* For an edge AB use the two vertex polynomials with inverse fourth powers
  of Euclidean distances to A and B at the **same physical point** x.
  At A the contribution from B vanishes to fourth order and conversely.
* Each rectangular side supplies an extension of its four edge blends.
  Let d be its nonnegative affine reference distance and t its two
  reference coordinates (in oriented order). On a prism the three side
  distances are barycentric coordinates. Compute corrected coordinates
  (u,v) as below. Weight each edge blend by 1/(a⁴+d⁴), where a is
  respectively u, 1−u, v, 1−v. On an edge, take the common physical edge
  blend. No face inversion is then necessary.
* Normalize the rectangular side extensions with weights 1/d⁴. Triangular
  ends need no extension because no neighbour attaches to them.

On the interior of a face the other side extensions have zero derivatives
through order two after weighting. On an edge, incident extensions differ
from the same edge blend by terms vanishing to fourth order in the distance
to that edge. At a vertex a nonincident edge on an incident face is
suppressed to fourth order, while both incident edge blends reduce to the
vertex polynomial to that order. In regular local coordinates these
rational normalized weights have derivatives of order j bounded by a
constant times distance to the power −j. For example, near two sides
multiply the reciprocal sum by both fourth powers. Its denominator then
contains the sum of those powers. At a corner apply this argument first to
the nearest edge, then to the vertex. Vanishing through order two follows.
These arguments require locally regular maps. A singular contact with
det J = 0 has no such physical inverse guarantee. Returning the incident
value there is not a certificate for physical derivatives.

### Why ordinary face coordinates fail

Dropping the third coordinate in each incident cell usually defines two
different transverse extensions of the shared face. Use instead the
two-jet of orthogonal projection onto that face. For its rational map
F(t), set T = DF, H = D²F, G = TᵀT, r = x − F(t). Expand the common
stationarity equation DF(t+δ)ᵀ(x−F(t+δ)) = 0 to second order.

    b = G⁻¹ Tᵀ r
    n = r − Tb
    c = G⁻¹ ( H[b,·]ᵀ n − Tᵀ H[b,b]/2 )
    δ = b + c

This gives the same projection modulo O(d³) from either chart on any
regular face interior. It includes the rotation of the tangent plane.
For a bounded extension use t + δ/(1 + ||δ||⁴/d²), evaluated as the
unmodified two-jet at d = 0. Since δ = O(d) near a regular face, this
change starts at third order. Its displacement is bounded by √d. No
Jacobian is clipped. No closest-point iteration or evaluation on an
extrapolated surface is needed. The projection is local to a face,
not a search for a point elsewhere on the solid.

## Scope, checks and reproduction

Call post::jets::Space::new on a complete unmodified Spline from the
constructors above. The input is trusted for material coverage and
completeness of its incidences. Reject invalid indices, weights, rows,
duplicate walls, inconsistent oriented traces and empty vertex bounds.
Space::sample takes an element index and a Path (point, velocity,
acceleration) in its local chart. It returns physical reference motion
and sparse triples of scalar weight, first derivative and second derivative
along that path. Prism coordinates satisfy 0 ≤ r ≤ s ≤ 1. Reject invalid
paths, failed tangent rank where projection is required and nonfinite
arithmetic. The additional evaluator is binary64. No tolerance is used to
decide which surfaces meet or which faces to smooth.

Use the same extracted history as in the direct construction. Run

    cargo run --release --locked --example post_uspline -- "$model" --direct --jets
    cargo test --release --locked --test mixed_sweep -- post::jets:: post::sectors:: --include-ignored --nocapture

The example reports the original extraction orders separately, then the
additional controls, support and setup time. Its sample timer includes
one evaluation per element and support counting. The historical --time
columns stop before this optional work.

The engineering checks exercise both original spline histories, both
orientations of equal-radius bores, fifty generated profiles with and
without a round, and fifty generated convex sectors with both treatments.
Translations, rotations and scale changes are included. For every face
and every local column, including those absent on one side, the test
pulls six common straight physical directions through both charts.
The inverse chain rule includes the acceleration canceling the map
curvature. Common speeds are scaled to keep the largest absolute parameter
velocity at one. Thresholds on the three scalar jumps are 1e-10, 1e-8
and 1e-7. The probes supplement the construction argument. They cannot
certify a whole face. A separate one-sided stencil checks actual interior
values against the returned derivatives. Broken incidence, a zero weight
and bad parameters must refuse. No numerical claim about a mechanical
field follows from those checks.

## Sources and distinctions

* [Thomas et al., §12.4, figures 56–57](https://coreform.com/products/coreform-iga/reports/usplines/usplines2022.pdf#page=56)
  show creases around triangles in the U-spline construction.
* [Grošelj et al., general mixed surface meshes](https://arxiv.org/abs/2611.40788)
  organize continuity data by vertex, edge and element. Their C¹ surface
  spaces with C² vertices are not a theorem about these rational volumes.
* [Majeed and Cirak, manifold-based smooth basis functions](https://arxiv.org/abs/1605.00423)
  combine local polynomial approximants with a smooth partition of unity.
* [Várady, Salvi and Rockwood, curved ribbons](https://salvi.chaosnet.org/texts/cr-patches.pdf)
  motivate side-dependent transfinite blending. The physical face projection,
  fourth-order volume weights and prism extension here are our construction.

