# Claim protocol · Local strong coupling on SolidCraft solids

Frozen before the new mechanical measurements. Base 996b3a801. This is a
finite feasibility comparison. No coverage or accuracy claim beyond these
parts. Use mm, N and MPa. Start from ordered design parameters. Generate
native cells independently of the B-rep. SolidCraft CLI builds editable
documents and exports STEP. Use that STEP for the FEM, never to fit the IGA.

## Cases and loads

- Development B, 60 × 40 × 12 plate with radius 8 boss centred at (30,20)
  and rising 10 above it. Development S, coaxial cylinders of radii 10 and
  6 with lengths 30 and 20 in order from the base. Both are from corpus25.
  Clamp the complete bottom. Run two separate unit tractions on the top disk,
  along positive X and negative Z. These challenge the stock interval limit,
  not a proof that no matching decomposition exists.
- Development M, the stock, four holes and height 17 in the contracting
  cut cycle test of tests/section_bridges/mixed.rs. Use that exact bridge plan.
  Require the conforming view refusal on this partition. Clamp x=0, apply
  unit traction along negative Z on x=200. No change of partition to pass.
- Reserved variants B2 and S2, run after fixing the development pipeline.
  B2 shifts the boss to (24,17), radius 6, rise 14. S2 uses radii 12 and 8,
  lengths 24 and 18. Same loads as B and S. No tuning to these variants.
  These are internal holdouts, not the independent unseen corpus of lot 2.

## Comparison

Linear isotropic small-strain elasticity, E=210000, Poisson ratio 0.3,
no body forces. Compare work of the applied traction (twice strain energy)
for every load separately, never average over cases. Record mesh sizes,
unknowns, mapped volume, integrated external force and moment, balance,
trace constraints, refinement changes and refusals. No peak stress verdict.

- Independent oracle, Netgen OCC reads the exported B-rep, one valid solid.
  NGSolve continuous quadratic tetrahedral FEM with curved geometry on disks.
  Three target mesh sizes B/B2 6, 4, 2.5, S/S2 5, 3.5, 2.25, M 16, 11, 8.
- Experimental trivariate IGA, exact native section spans extruded at
  physical heights, rational tensor Bernstein bases of at least degree two,
  C0 displacement continuity by strong restriction or exact trace equations
  only. No global propagation, mortar, penalty or Nitsche. Uniform in-plane
  subdivisions 1, 2, 4 per input span, proportional axial refinement.
  Check positive Jacobians at integration points, constant and affine
  reproduction, quadrature sensitivity and constraint support. Sampling
  alone does not certify geometric validity. Check STEP vs intended material
  and integrated geometry before interpreting a mechanical comparison.
- Pilot gates per load, relative work difference (FEM denominator) at most
  2% at the finest common comparison, last relative change at most 1% in
  each sequence, force and moment imbalance below 1e-6 relative to total
  force and force times largest dimension. B-rep volume and integrated IGA
  volume within 1e-6 relative to analytical material. Compare work under
  increased quadrature on the middle IGA discretization within 0.1%.
  Report constraints or missing validation independently. Extra levels
  may diagnose failed gates but never replace them. No extrapolation claim.
  A resource failure, unresolved coupling or incomplete check remains open.
