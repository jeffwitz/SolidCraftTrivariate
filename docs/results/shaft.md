# Finite cylinder with an independent analytical reference

[Protocol at 83a478ed](shaft-protocol.md) · [Measured data](shaft.json) ·
[Tutorial, derivation, sources and reproduction](../rtd/tutorials/shaft.rst)

This comparison uses an isotropic cylinder under combined classical
torsion and a single static end mode. The traction satisfies the
free-wall condition at the circular rim. Two independent integrations
of torque and end work agree with the closed forms within the frozen
relative tolerance. Additional centred difference diagnostics use a
0.0001 mm step. They check Hooke's law and stress divergence away from
the axis. They do not replace the analytical equilibrium proof.

The driver in tests/references/shaft_exact.rs sends spatial tractions to
the Rust boundary integrator at quadrature points. The constant vector in
that test is an amplitude input to the callback. Sending that job alone
to the public solver would apply a different load. No new job format or
desktop feature is involved. No displacement values from the analytical
solution enter either stiffness system. Only the base is fixed.

## Geometry and budgets

The exact cylinder has volume 300π mm³. Its cross-section contains one
central quadrilateral and four surrounding charts at each of three axial
layers. After subdivision into m Q2 intervals per chart edge, the C⁰
cross-section has 5(2m)² + 2(2m) + 1 distinct scalar nodes by Euler's
formula. Multiply by 6m unclamped axial nodes and three components.
The original THB targets assumed too many boundary nodes. They remain
11070 and 25416 as frozen, although the actual C⁰ dimensions are
10422 and 24264. These are similar budget bands, not equal sizes.
The algebraic residual is relative to each reduced right-hand side.

All comparisons use one fixed plane, including 7680 points in the last
2 mm. The three initial FEM grids have 9,378, 20,880 and 56,874 free
displacement DOFs. The independent FEM has straight boundary facets, which change
the applied torque as well as stiffness. For this reason neither the
energy bias nor its square root is used as a stress error estimator.
See the tutorial for numerical results and maps. No extrapolation to
notch singularities or to other geometries is implied.

## Paired FEM comparison

[Additional protocol](shaft-matched-protocol.md) · [Paired records and all mesh size attempts](shaft-pairs.json) · [Signed maps](../rtd/tutorials/shaft-pairs.png)

The six dimension gaps range from 0.32% to 0.84% after rounding.
The lower-budget FEM pairs have 10,509, 9,324 and 11,112 free DOFs
for C⁰, selective C¹ and THB respectively. The same
46,080 physical points are present in every solution. All relative
residuals are below 1e-8. At the higher budgets the measured errors are

| Space | Free DOFs | Cut displacement % | Tensor % | End tensor % | Energy bias % |
|---|---:|---:|---:|---:|---:|
| C⁰ | 24264 | 1.048 | 9.144 | 13.277 | −0.910 |
| FEM | 24342 | 0.513 | 4.886 | 8.727 | +0.046 |
| Selective C¹ | 22242 | 0.210 | 3.090 | 4.661 | −0.176 |
| FEM | 22425 | 0.542 | 4.952 | 8.813 | +0.044 |
| THB | 25326 | 0.189 | 2.668 | 3.449 | −0.138 |
| FEM | 25527 | 0.481 | 4.272 | 7.524 | +0.028 |

FEM has lower field errors than C⁰ in both pairs. The signed energy
biases compare different domains and cannot rank energy-norm errors. Selective continuity and THB have lower field
errors than paired FEM here. On the higher C⁰ run, 95.87% of the squared
tensor difference comes from the in-plane block, 2.76% from axial
shear, and 1.37% from axial normal stress. Even the selective field
has a high in-plane share, but its absolute error is much smaller.
A useful independent control would remove only the Bessel term and test
physical twist reproduction with geometry-weighted versus polynomial
bases. This campaign does not attribute the difference to one cause.
