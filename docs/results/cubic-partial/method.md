# Shared traces on a native span

For the two archived bodies, split the planar map only at its original
knots. Use the external column_field.Traces routine with exact rational
samples at degree three to propagate contact endpoints, including those
induced by another chart. Keep one denominator for each trace piece.
A reversed piece reverses its coefficients. Identify its end coefficients
by exact physical point and its interior coefficients by the oriented
sequence of exact stations. This assumes a single bonded manifold and
the input contract of the vertical solver. Never identify by a spatial
tolerance. The 131-body script uses a numerical clustering heuristic
for estimates only.

## Extension

Let B_i and C_j be open cubic B-splines with simple internal knots on the
two span axes. Write W for the geometric denominator and w_ij for its
coefficients. Degree elevation and refinement here use numerical
collocation at Greville points. Keep all interior coefficients a_ij.
On a side s take the endpoint basis E_s in the transverse coordinate,
the original restricted W_s and the common piecewise rational spline
T_s, including the corner values. Form the displacement numerator as

    sum_interior B_i C_j w_ij a_ij
    + sum_s E_s W_s T_s
    - sum_corners B_i C_j w_ij a_ij

and divide by W. The last term subtracts the double-counted corners.
At a side the opposite endpoint function vanishes and the two incident
sides contribute only the corner terms. What remains is W_s T_s divided
by W_s. This gives the same displacement on both charts even when
their original denominators are not proportional. Zero trace forces
all trace coefficients to vanish. The remaining interior functions are
independent by the tensor product basis and positive weights.

Constants and coordinates are reproduced because the common trace gauge
comes from one polynomial chart of degree at most three on each piece.
The geometric numerator is recovered by the same boundary-row identity.
A smooth knot inside a trace does not introduce a C0 break. At a contact
mark the trace can be C0 and the lift can carry that derivative jump into
the first transverse cell. The full enriched field is therefore **not
globally C2 inside every span**. The correction ends with two vanishing
derivatives at the first simple transverse knot. A one-cell direction has
four coefficients with either cubic multiplicity choice.

Take a tensor product with open cubic splines on the common physical
height intervals, sharing the endpoint at each new level. Only occupied
slabs enter assembly. No extra CAD parents or contact multipliers are
created. Union the breaks for integration, including contact marks and
the independent knots of both edges. These quadrature cuts have a cost
even when the unknown count decreases.

## Checks and boundaries

Test all shared planar coefficient rows in both orientations at eleven
stations per directed piece. A bound on a sampled difference is a
diagnostic. The shared-trace identity above explains continuity for the
ideal space. Test affine reproduction separately in the plane and in
height, then evaluate the independent displacement (xz², yz², 0) and
its physical stress tensor at the 200 registered points before solving.
Use the same physical points for both spaces and all FEM grids.

Only the vertical, partial-contact test profile is exercised. No proof
of regularity is added by sampling. Non-affine height, cracks, material
interfaces with slip, general trimming, singular rails and an adaptive
estimator are outside this comparison.
