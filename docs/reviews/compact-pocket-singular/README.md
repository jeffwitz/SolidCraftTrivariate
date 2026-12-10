# Singular compact pocket mechanics

## Scope and implementation

A reproducible research profile handles the five-parent, sharp circular pocket
on two native bodies. It uses the repository's existing independent SciPy
rational Q2 assembler and the tensor and Duffy evaluators from
[the earlier reception](https://github.com/jeffwitz/SolidCraftTrivariate/blob/c6ab7759122ac55cd45cb7318f47932ebf02401e/docs/results/2026-12-09-blind-pocket-iga-report.md).
The new profile applies the Duffy rule to the **stiffness** on incident cells.
The earlier experiment used Duffy for its manufactured-solution error oracle.
Global coefficients are identified on exactly matching rational traces,
accounting for partial domains, permutations, reversals and constant weight
gauges. All new analysis breaks have multiplicity two. Persistent geometry is
read-only. See the [reception protocol](protocol.md).

## Energy-space argument

The [exact check](../../../scripts/experiments/compact_pocket/certificate.py)
extracts transverse Bernstein nets from each original parent. It verifies
positive weights, constant positive axial extrusion length on each span and
the homogeneous planar determinant numerator P = det(H, H_u, H_v). Positive
Bernstein bounds on the regular cells, after dyadic subdivision where needed,
exclude interior, face and edge zeros there. In the compact center every
coefficient is positive except the four corner coefficients, which are exactly
zero. Positivity on the open edges and interior follows from the Bernstein
basis. At each corner the planar differential has exact rank one. The axial
derivative is independent, so the three-dimensional Jacobian has rank two on
each entire corner rail.

Both inward first derivatives of P are strictly positive. Taylor expansion in
the two inward coordinates s,t and the positive lower bound on W therefore
give c(s+t) ≤ det J ≤ C(s+t) near each rail, uniformly in the axial coordinate.
All 27 rational basis functions on each Q2 span have bounded parametric
derivatives because they are quotients of polynomials with a positive
denominator. All entries of adj J are bounded. For every scalar basis
function, |grad_x N| ≤ C/(s+t); consequently every pair of elasticity
basis functions has absolute stiffness density bounded by C/(s+t).
Its integral over [0,h]² is 2 h log 2, times the finite axial length. This
covers every displacement component and all linear combinations. The
displacement traces match on shared interfaces, giving an H¹ field across
the material; the singular rails have zero volume. No coefficient constraints
are needed for this witness.

Each corner box is integrated as two triangles with (s,t)=(r,ra) and
(ra,r), scaled to the subcell. The radial Jacobian cancels the 1/r growth.
Cells containing several singular edges are subdivided transversely for this
quadrature only. The regular cells retain tensor Gauss integration.
