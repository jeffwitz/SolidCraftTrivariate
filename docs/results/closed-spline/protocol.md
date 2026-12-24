# Closed profiles on two levels · offline protocol

Base 6342d2359. Freeze [eight recipes and 18 physical sites each](../../../scripts/experiments/strong_fem/spline_cases.py)
before running. Circle, ellipse and convex periodic cubic for development.
Reserve both asymmetric concave runs until the pipeline is fixed.
Compare internal and transverse left-edge cuts. Require one valid solid
per STEP, zero OCCT difference material in both directions, consistent
bounds and volume within 1e-6 relative using accurate integration.
Check Rust structure, oriented joins and closed-span regularity on every
native parent. Any unverified or failed case stays visible. Never derive
construction data from the B-rep.

Clamp x=0. Load the remaining raised top at 1 MPa towards -Z.
Use E=210000 MPa, nu=0.3. Two independent cubic tetrahedral meshes of
each actual SolidCraft export (bulk 5/4 mm, joint 1.5/1 mm, probes
1.25/0.85 mm). Use strong rational restriction on nested grids only.
Planar Q3, axial Q2 with quadratic grading towards the joint, n=2,3
lower elements per axis, bisect the first and last planar intervals on
the upper side. Eight planar Gauss points, repeat final at twelve, four
axial. Preserve the lower grid. Check exact identity on whole traces,
shared rows and coordinate reproduction, six rigid modes and nine affine
energies. No penalty or multiplier.

Use the [crossing thresholds](../cross-step/protocol.md) for FEM stability
(1% work and displacement, 5% stress and von Mises), final IGA to finer
FEM (2%, 10%), IGA work change (1%), quadrature work change (0.1%),
IGA volume, loaded area, wrench, equilibrium and residual (1e-6).
Relative Euclidean norms per group for displacement, full tensors and
von Mises. Report all misses. No conditioning, cost, peak stress or
general coverage claim. No aligned baseline in this study.

Before the first circle build, corrected the unknown command sketch.circle
to sketch.circle.center. The input centre and radius are unchanged.
