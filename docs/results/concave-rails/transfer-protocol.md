# Claim · Nonmatching traces at loaded concave rails

Freeze on c51029347 before new tests. Use the existing step and annular
boss. Hold the boss back until the nonmatching step implementation.
Preserve the accepted R2 material, parent counts, both transverse contact
rows, original oblique step partition and baseline cubic spacing.
Use a 2:1 nested longitudinal refinement on the high column only, with
two and four intervals per native span on the respective sides. The
contact covers only the lower part of the high wall, through z=7.
Tie the finer rational control rows by homogeneous knot insertion.
Do not require equal normal derivatives. No penalty or multiplier.

Use levels 8 and 12 from cubic-protocol.md, order 6 and order 9 also on
the primary level 12. Check the original non-affine displacement from
slot_field.py with free sides and base clamp, zero, one and two contact
rows on the coarse grid and both rows on the finer grid. Record integrated
stress error and approaches from the strip and neighbour. Require lower
integrated stress error on refinement with both rows. Verify trace
identity, affine reproduction, rank after restraints and interface
coefficient errors below 1e-8. Preserve negative controls.

Apply the original varying pressure and bottom clamp with end rollers
to the step. Apply 1 MPa positive x traction on the annular top z=11
with bottom clamp to the boss. Use reflection across y=0 and antisymmetry
across x=0 on the quarter. Compare to the prior independent Fourier T6
step and a new meridional T6 first-harmonic reference for lateral bending,
h=0.05, 0.025 and 0.0125 mm. Use the complete cubic probe set and same
13 physical longitudinal stations per span. Record both wall sides.
Also probe the contact limits by derivatives. Keep the existing 1%
reference stability, 2% peak, 5% raw pointwise and 0.5% energy and
displacement limits. Check balances, residual below 1e-8, stored entries,
scaled condition estimates and unchanged geometry. No threshold tuning.
No inference about arbitrary nonnested or nonproportional interfaces.

## Finite termination

A separate specimen extends the bottom 3 mm of the step from y=10 to
14. The R2 fillet exits onto a real free end wall at y=10 above the
shelf. Use the same nonmatching coupling. Retain the roller at y=0 only,
clamp the full bottom, put 1 MPa downward pressure on z=11. This is a
planar termination, not a variable-radius runout. Validate the additional
design material independently against FreeCAD, including the two-way
STEP difference, incidence and determinant. Keep the design unchanged
across mesh levels. Use the same two analysis levels and order check.
Compare with independent quadratic tetrahedra on the FreeCAD reference
at 1, 0.7 and 0.5 mm. Compare energy and displacements at the cubic
interior probes and 125 seeded shelf points (seed 20261226). Include
one-sided probes on the rail through its free end and record the
maximum on the end. Any unresolved FEM stress reference or probe outside
its curved approximation makes the local result indeterminate. Retain
failures. No release or product admission.
