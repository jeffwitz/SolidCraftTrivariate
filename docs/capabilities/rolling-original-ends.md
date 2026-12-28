# Rolling strip on original station surfaces

**Capability.** `edge_ops::rolling::whole::fit` takes an isolated certified
polynomial parent of total degree at most two, a station axis, two
cyclic side bits, a positive physical radius and a rectangular span
budget (positive, even across the arc). The returned bicubics specify
inward coordinates a,b in the **original** stock F(u,a,b) for every
u in [0,1]. This includes the two actual cap surfaces. The contacts
can run outside the end of the trimmed faces on the unique polynomial
continuations. The caps clip the rolling surface and do not constrain
the sphere. The bound is in mm on the quantized input. The operation
does not edit its operand.

## Target and enclosure

Work in the orthogonal rational part frame, with squared norms in the
metric and lengths divided by the radius. At fixed u and arc parameter
z, solve for two support points A = F(u+l,v,0), B = F(u+r,0,t), a common
center C, one positive weight w and the two trim parameters a,b.
Measure C relative to F(u,0,0). Impose unit length and orthogonality
to both support directions on each center-to-contact vector. With
D = A−C, E = B−C, h = 1−z, impose

    w² = |(D+E)/2|²
    w (1 + 2hz(w−1)) (F(u,a,b)−C) = h(hw+z) D + z(zw+h) E.

For 0 < w < 1 this is the rational minor arc through the two contacts.
The station is fixed on the result. Neither contact is pinned to it.
Thus one section generally samples several spheres.

Numerical Newton steps and shared, dyadic Hermite jets propose ten
bicubics. Clamp the value and first cross derivative of the vanishing
coordinate at each rail for exact tangent contact with the support.
Each residual is a polynomial of bidegree at most (12,14), including
the two arc factors. Enclose its values at 15 distinct rational nodes
per direction with outward arithmetic. Convert by exact Lagrange
interpolation to Bernstein form on half intervals, enclosing matrix
entries before multiplication. The hull encloses every residual even
between nodes. No correctness assumption on transcendental values or
floating point inverses enters this step.

On each subrectangle use a fixed approximate inverse M and the weighted
infinity norm with component half-widths W. Bound the preconditioned
residual by rho and the derivative defect I−MJ by q on the full tube
about the proposal. Require q < 1 and rho/(1−q) < 1. This gives a
unique solution in the tube by contraction at each parameter pair.
The inverse is nonsingular by the defect bound. Continuous proposals
with the same widths give the same branch at every subdivision.
The physical error is bounded by the latter ratio times the sum of
the two trim half-widths times the corresponding maximum physical
speeds. Require at most APPROX. The bound applies to the whole strip,
including both contacts and caps. Other distant solutions are irrelevant.

## Clearance and admission

On the extended parameter box [−1/8,9/8]³, a quadratic secant equals
the midpoint derivative times its parameter difference. In part-frame
coordinates require strict row dominance with a physical margin over
two radii. Applied to the largest parameter difference, this proves
injectivity and separation of the ball from either opposite wall using
the contact on the facing wall. Require the two longitudinal support
stations in this box, the transverse contact coordinates strictly
inside, and inward normals. For an increment d along either support,
the increase in squared distance to the center is

    |J_mid d|² − (C−contact) · H[d,d].

Enclose the two-dimensional form over the entire extended support and
require a positive leading entry and determinant. Each ball therefore
meets each continued support only at its contact. At either extreme
of the minor arc injectivity identifies the exact support coordinate.
The open arc cannot meet either support, so continuity from the
opposite endpoint keeps both coordinates positive. The upper bounds
are checked separately.

Refuse missing proofs, insufficient fit or subdivision budget, oversized
grids, non-polynomial weights, higher terms or multiple source spans.
No truncated fallback. This surface certificate alone gives neither
a certified solid nor an analysis space. `cargo test --profile checked
--test whole_rolling` covers the planar radius oracle, curved and saddle
ends, exact jet joins, 50 seeded warped parents, similarities and
near misses.
