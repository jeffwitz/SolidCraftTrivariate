# Residual cap geometry refusals

The [T2 sweep](../reviews/cap-plan/README.md) retains CAD refusals on
the first holes of gen06 and gen11 and outer contours of gen10, gen11,
gen16 and gen22. The seed and sizes are in tests/cap_plan_t2.rs.
The fixed partition editor either proves a negative determinant or
cannot prove the requested bound. Inconclusive is not a negative witness.

The original editor and the separate compact band search on the baseline
did not produce a certified replacement on these residual cases. On the
gen11 outer contour the band search also reported a mismatched interface.
No quadrature rule repairs a negative Jacobian or a mismatched interface.
Keep these transactions refused. The next geometry option is a coupled
repartition of the support with fixed exterior traces. Agree on the O2–O5
junction geometry, particularly the reentrant surface and unequal-radius
transition, before changing the design target. No decision is needed
for the exact integration fallback on accepted maps.
