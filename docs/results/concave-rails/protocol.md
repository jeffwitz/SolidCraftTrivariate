# Claim · Loaded concave rails on two public solids

Freeze before measurement. This is a finite test on two manufactured bodies.
The previous annular boss is development data, excluded from this test.
Use the oblique step as the first specimen, the blind pocket as the held-out
specimen. No selection, calibration or threshold changes between them.
Keep failures. This does not estimate population coverage or admit a solver.

## Cases, geometry and load

All lengths in mm. Isotropic linear elasticity E=210000 MPa, nu=0.3.
Clamp z=0. Uniform inward pressure 1 MPa on the horizontal face at z=11.
All other physical faces are free except the step end rollers below.

* Step. Extrude the section with corners (5,0),(16,0),(16,5),(10,5),
  (10,11),(5,11) along y from 0 to 10. Fillet the reentrant corner R2.
  Fix only u_y at the two y ends. Split at y=5+0.35(x-10), including
  through the radius. The oblique wall must remain oblique.
* Pocket. Revolve the section with coordinates (0,0),(15,0),(15,11),
  (10,11),(10,5),(0,5) about z, R2 at the reentrant corner.
  Include the centre of the floor. Use reflection planes x=0 and y=0
  for the 3D solve. Compare full forces, volumes and energies.

Independent FreeCAD primitives and rolling fillets against STEP in both
directions. Check the original and treated parent sets, partial incidence,
closed-span determinant and exact native interface validation. No mesh
change to native bytes. Test the previous non-affine control before load.

## Measurement

Independent Gmsh T6 sections in plane strain and axisymmetry, Gauss6,
sizes 0.05, 0.025, 0.0125 with the prior boss distance field. Use the
last as reference. No stresses averaged across elements. IGA uses the
three displacement components, strong traces and both smooth-contact rows.
Use the previous boss profile and spacing (s+4s²)/5, with
(local, background, per longitudinal span) = (12,6,1), (24,8,2),
(36,10,2). Six Gauss points per direction with Duffy corner treatment.
Check order 9 also on the first level. Check the support reactions,
moments, scaled conditioning and trace compatibility. No global C1 tie.

Freeze the prior probe recipe (boss probe.py SHA256
44d13274fa80b00fa0bf5de8aa46ebd9aae9994d95296638c212dcd40def57cb).
Retain its arc angles, distances through 1 mm, five cusp paths, 13
directions in each adjacent quadrant and seeded interior probes. Include
all current transverse knot sides. Include both ends and 13 stations per
longitudinal span. Map x to 20-x for pocket contact probes. Use the
actual background maps for global displacement probes, adding 125
points per centre span with the same RNG. Also scan both wall sides
at 0.001 mm intervals and 501 geometric distances from 4e-6 to 1 mm.
Record signed extrema and the worst location including the rail station.

Apply the [stress decision](../../decisions/2026-12-26-concave-fillet-stress.md)
to each case. Peak 2%, pointwise 5%, energy and vector displacement 0.5%.
Require finest FEM local changes below 1% and both global changes below
0.5%. Use the full maximum absolute reference component for the tensor,
separate maxima for von Mises and signed arc tangent. Frame x,z,y on the
step and r,z,theta on the pocket. Treat unresolved limits separately.
Record coarse failures even if the fine level passes. Any further
exploration must remain separate from this frozen sequence.
