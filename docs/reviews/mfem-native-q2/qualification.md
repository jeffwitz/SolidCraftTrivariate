# MFEM serial NURBS adapter acceptance

Kind: Capability. The operator transfers complete-interface, single-span
rational Bernstein Q2 hexahedra into the MFEM NURBS mesh format. The supplied
analysis manifest must carry the certified scalar DOF topology and exact
homogeneous geometry, with one control net per analysis cell. All six sides
of each patch must be accounted for. The geometric model remains read-only.

Before comparing the independent assembly and solve, freeze these checks:

* 50 generated rotated/translated/rescaled rectangular prisms and a two-patch
  affine extension: verify the uniaxial solution with zero Poisson ratio,
  energy, reactions and all control coefficients to 1e-8 relative. Compare
  physical maps and Jacobians at fixed interior parameters to 1e-10 relative.
* Test 3D C0 coupling with a nonunit homogeneous gauge on one parent, and
  reject inconsistent rational gauges and missing or duplicated side coverage.
* Repeat a curved rational map as part of the ten-patch FieldCraft h0 fixture.
  Use the exact manifest from 0bb73ff, q16, E=210000 MPa, nu=0.3,
  x-traction 6.25 MPa (2000 N resultant), all components fixed at y=0.
  Require the 171 scalar, 513 vector, 423 free DOFs of the reference. Require
  relative map and derivative errors <=1e-10, force equilibrium <=1e-6,
  free residual <=1e-8, energy difference <=1e-6 and displacement coefficient
  difference <=1e-5 against the published independent q16 solution. Archive
  the coefficient and sampled-field arrays separately from summary results.
* MFEM v4.9 tag points to d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec,
  BSD-3-Clause, external library, serial, release, no METIS. Build upstream
  ex2 and the adapter from the same CMake configuration. Run upstream ex2 on
  beam-hex-nurbs.mesh without visualisation separately from the adapter.

Curve conformity or analysis admissibility outside the above class is open.
