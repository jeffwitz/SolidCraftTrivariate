# Claim. Energy sensitivity to placement of one perforated section

This is a fixed diagnostic of a solved case, not an estimate of success
on unseen parts. The original flange and the drawing turned by 17 degrees
already showed a difference of about 1.1 percent in strain energy in
the engine at 30 mm. The placements, loads and designs are public.
Freeze this protocol before inspecting the finer grids. Reserve the
31.25 degree drawing as a held-out control. Report refusals or failures
as such and keep the original pair even if the control cannot be built.

## Reproduction set and checks

* Use the input `tests/regressions/plane_partition/flange_eight_holes.json`
  and the drawing transform from kernel `85190996351204af524b6c736fa344579b1eb5f1`.
  Save separate SolidCraft files at 0, 17 and 31.25 degrees. The transform
  rounds coordinates to six places. The physical inputs can differ by this
  rounding. Do not equate part names with identical geometries.
* Pair that kernel with FieldCraft `e08e9e83a30c79375fbfb5518ff242d724afdc6a`.
  Select the complete starting cap of the stock and the top of the
  raised annulus by persistent name. Fix all three components at the
  base and apply 1 MPa inward on top. Linear isotropic elasticity,
  E = 210000 MPa and Poisson ratio 0.3. No other loads.
* Solve through the engine in release mode. Verify the STEP of each
  drawing, one closed body, selected surface identities, host and
  parent volumes, force and reaction against the independently measured
  cap area. Require relative agreement to 1e-6 for these checks.
  Keep separate ledgers of refused settings, missing rows, non-finite
  output and failed verification. One bad setting cannot earn a pass.
* Uniform native IGA spacing of 30, 20, 12 and 8 mm. Additionally
  run the existing edge refinement at 30 mm. No modifications to
  the automatic decomposition, budget, controls or supports to
  accommodate a difficult orientation. Save the number of parents,
  knot spans, unknowns, resultant and energy for every completed solve.
* Same named STEP from each drawing, independent Code_Aster 18.2.1
  with Gmsh 4.15.2 and TETRA10. Use the existing public reference
  script, uniform 10, 7 and 5 mm and graded 18, 12.6 and 9 mm.
  Retain the 700000 unknown cap. Run one solve at a time and
  reserve 100 GiB of free space. Retain all raw rows.

## Interpretation

Compare strain energy for each setting using (turned minus original)
divided by the original at that setting. For each family and placement
also report the change on the two finest completed grids. Keep failed
rows in the inventory and mark which grids are compared. Describe the
observed sensitivity as reduced only when the absolute relative
difference at the finest common uniform spacing is smaller than at
30 mm. Flag any matched spread above 0.5 percent. Assess the held-out
placement separately under the same test. Uniform placement sensitivity,
comparison with TETRA10 and the change with grid size are separate.
Neither sequence gives an exact reference. Do not rank methods by the
largest energy or infer convergence of local stresses from global work.
