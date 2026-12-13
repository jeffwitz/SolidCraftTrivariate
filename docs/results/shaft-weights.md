# Does the geometric denominator explain the shaft discrepancy?

[Protocol committed before solving](shaft-weights-protocol.md) at f67b5c6e ·
[All checks and field errors](shaft-weights.json) ·
[Original paired FEM](shaft-pairs.json) ·
[Derivation and reproduction](../rtd/tutorials/shaft.rst)

## Experimental scope

Six unchanged discrete dimensions, two load cases, two numerator
conventions. We retain the original six polynomial combined fields,
including their measured FEM comparators. We solve 18 new systems.
The independent Python sampler inverts the 15 charts once and evaluates
the fields on 46,080 physical points. It rechecks the original results
against the earlier cell-wise inversion. The displacement and tensor
discrepancies in this cross-check are below 2e-14 relative.

V is the original polynomial space. The second space consists of
quotients v/W for v in V, using the actual fixed CAD denominator.
W is positive by the tensor Bernstein hull and the positive stored
weights. Each source chart has a single span of degree at most two
per axis. We evaluate W in exact arithmetic on the fine nodal lattice
and require a common gauge on each trace. Nine equal face samples imply
identical biquadratic denominator traces. On each promoted face we
also compare the normal jet in the certified transition using exact
one-sided Q2 derivatives. For THB the coarse tensor space already
contains the chart denominator. THB retains the coarse space. We
divide rows of the numerator lift by nodal W before assembly.
The exported values are physical displacements, so reconstruction uses
W times those values at the nodes and divides the interpolant by W.
The sampler evaluates the original homogeneous map with SciPy splines
and applies the quotient rule independently of the Rust field code.

These are equivalent rational function spaces, not a requirement that
the solver store a particular normalized control basis. The experiment
does not extend the public solver or accept arbitrary degree-four maps.
No CAD parent, mechanical job or public selector changed.

## Separate the errors

Let a denote the classical stress error, b the error for the additional
mode obtained by subtracting classical from combined solutions. The
squared error of the combined loading is the sum of the two squared
norms and twice the inner product. The JSON keys classic_sq, mode_sq
and cross all use the same denominator, the squared norm of the
analytical combined stress. The key mode_relative instead normalizes
the mode error by the analytical mode alone.

For C⁰ at 24,264 free DOFs, the polynomial squared relative error
is 0.00465640 + 0.00122419 + 0.00248051. The positive interaction
is substantial. Rational weighting reduces the classical contribution
below 4e-21 and the interaction below 7e-14 in magnitude. The remaining
squared relative error is approximately 0.00065198. Relative to the
end mode itself the tensor error drops from 10.61% to 7.74%.
Thus the classical part explains much of the discrepancy, but the
non-polynomial end mode still needs resolution.

An additional diagnostic interpolates the exact classical displacement
at the original C⁰ nodes without solving. At n=4 the polynomial
interpolant alone gives 7.63% tensor error, the rational one below
1e-13 relative. This diagnostic is separate from the frozen solve
checks. JSON interpolation keys give n and a weighting flag, followed
by displacement and tensor relative errors.

In the paired records, original and w are polynomial and rational
combined fields respectively. The p and r entries are their classical
counterparts. Energy biases are signed. Error values are fractions.

## Results against the analytical combined field

| Field | IGA free | Polynomial tensor % | Rational tensor % | FEM tensor % | FEM free |
|---|---:|---:|---:|---:|---:|
| C⁰ 3 | 10422 | 14.377 | 4.209 | 7.818 | 10509 |
| Selective 5 | 9264 | 6.997 | 1.804 | 7.210 | 9324 |
| THB 3 → 6 | 11076 | 5.210 | 1.215 | 6.722 | 11112 |
| C⁰ 4 | 24264 | 9.144 | 2.553 | 4.886 | 24342 |
| Selective 7 | 22242 | 3.090 | 0.845 | 4.952 | 22425 |
| THB 4 → 8 | 25326 | 2.668 | 0.615 | 4.272 | 25527 |

All six classical controls pass the displacement, full stress and
energy thresholds. All 18 new solves pass the relative residual gate.
The rational combined solutions improve the sampled stress and
displacement errors over both comparators on the retained section.
The faceted FEM energy bias cannot rank methods against the true cylinder.
See the [energy diagnostic](affine-admission.md) for the Galerkin assumptions.
The FEM meshes have up to 0.84% more free components and retain
their original faceted boundary. Neither solver was tuned to the
analytical section. No speed or universal accuracy inference follows.
