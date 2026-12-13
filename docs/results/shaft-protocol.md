# Finite cylinder verification

Use the audited tall cylinder, translate its axis to the origin and scale
its 36 mm length by 1/3 to z in [0,12] mm. R=5 mm. Clamp the base.
Use E=70000 MPa, nu=0.33, free side and end traction in the azimuthal
direction r/R + 2 J1(k r) MPa where kR is the first positive zero of J2.
Check against the separated solution derived in the tutorial, computing
the root and Bessel functions independently in SciPy. Hold back the
classical torque and end-work energy identities as integral checks.

Rust certified Q2 order 8 C0 at n=3,4, selective at n=5,7 and two-level
THB at n=6,8 focused at the loaded centre targeting the corresponding
C0 counts 11070,25416. Independently solve straight P2 tetrahedra with
Gmsh targets 1.35, 1.0 and 0.7 mm. Report actual free dimensions without
assuming identical budgets. Require relative algebraic residual <1e-8.
Verify analytical torque and energy by independent end quadrature to
1e-10 relative. Record energy, relative displacement and full stress
Frobenius errors and von Mises maps on the same longitudinal section,
angle 0.17 radians, 192 by 240 midpoint samples spanning signed radius
±4.75 mm and height 0 to 12 mm. Require complete sampling. Compare the
last 2 mm separately. No assumed convergence rate or ordering. Section
errors are discrete and do not estimate the full volume norm.
