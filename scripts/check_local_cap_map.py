#!/usr/bin/env python3
"""Exact symbolic checks for the local-cap-map witness (requires SymPy).

This verifies polynomial identities, not sampled positivity. Positivity and
global injectivity follow from the displayed nonnegative-factor formula.
It does not qualify arbitrary Coons parents or arbitrary localization masks.
"""

import sympy as s

u, v, t = s.symbols("u v t", real=True)
L, a, b, z0 = s.symbols("L a b z0", positive=True)
q = 1 + t**2
delta = 2 * a * t**2 / q
zf = z0 + 2 * b * t / q
zlin = z0 + b * t
x = L * u + (1 - u) * delta
z = zlin + (1 - u) * (zf - zlin)
F = s.Matrix([x, v, z])
jacobian = s.factor(F.jacobian([u, v, t]).det())
positive_form = b / q**2 * (
    2 * L * (1 - u) * (1 - t**2)
    + u * q * (a * (1 - t**2) + (L - a) * q)
)
assert s.cancel(jacobian - positive_form) == 0
assert s.cancel(x.subs(u, 1) - L) == 0
assert s.cancel(z.subs(u, 1) - zlin) == 0
assert s.cancel(x.subs(t, 0) - L * u) == 0
assert s.cancel(z.subs(t, 0) - z0) == 0
assert s.cancel(((x - a) / a) ** 2 + ((z - z0) / b) ** 2 - 1).subs(u, 0).cancel() == 0
assert s.cancel(jacobian.subs(t, 1) - b * u * (L - a)) == 0
assert s.cancel(jacobian.subs(u, 0) - 2 * L * b * (1 - t**2) / q**2) == 0

# Exact tensor-Bernstein coefficients of K=q^2*J/b, before multiplication
# by the positive q^2 factor in the homogeneous Jacobian numerator.
def bernstein_coefficients(polynomial, degree):
    power = s.Poly(polynomial, t)
    return [s.simplify(sum(
        power.coeff_monomial(t**j) * s.binomial(i, j) / s.binomial(degree, j)
        for j in range(i + 1)
    )) for i in range(degree + 1)]


K = s.cancel(jacobian * q**2 / b)
bernstein_rows = [bernstein_coefficients(K.subs(u, end), 4) for end in (0, 1)]
assert bernstein_rows == [
    [2 * L, 2 * L, 5 * L / 3, L, 0],
    [L, L, (4 * L - a) / 3, 2 * L - a, 4 * (L - a)],
]

# The map has a single denominator and tensor degree (1,1,3).
homogeneous = [s.cancel(x * q), v * q, s.cancel(z * q), q]
assert all(s.denom(p) == 1 for p in homogeneous)
assert [max(s.degree(p, axis) for p in homogeneous) for axis in (u, v, t)] == [1, 1, 3]

# General rational localization S/W, with no increase of planar degree.
W, S, X, Y, Dx, Dy, offset_num, height_num, zl = s.symbols(
    "W S X Y Dx Dy offset_num height_num zl"
)
Z = W * q * zl + S * (height_num - q * zl)
assert s.cancel(Z / (W * q) - (zl + S / W * (height_num / q - zl))) == 0
assert s.cancel(Z.subs(S, 0) / (W * q) - zl) == 0
assert s.cancel(Z.subs(S, W) / (W * q) - height_num / q) == 0

print("Exact local height and protected-face identities: PASS")
print("Exact fillet (a=b) / ellipse profile identity: PASS")
print("Exact tensor degree (1,1,3), common denominator 1+t^2: PASS")
print("Jacobian nonnegative-factor identity: PASS")
print("Exact degree-(1,4) Bernstein numerator rows:", bernstein_rows)
print("For L>a>0, b>0, 0<=u,t<=1: J>0 except u=0,t=1.")
print("Global injectivity: x_u=L-delta>0; at fixed x, dz/dt=J/x_u>0.")
print("S/W homogeneous localization identity: PASS")
