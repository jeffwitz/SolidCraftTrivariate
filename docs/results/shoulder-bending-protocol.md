# Claim protocol · Local shoulder refinement and similar field sizes

Freeze before new field solves. Baseline cddc2647d. Previous B2 global
work results are known. This follow-up tests the same unaltered geometry
under the same loading. It cannot change the prior failed gates.

- Development case B2, radius 6, axis (24,17), height 14 above the
  60 × 40 × 12 plate. Hold B, radius 8 at (30,20), rise 10, for a repeat
  after locking this pipeline. Neither is an unseen design. Clamp z=0,
  +X traction 1 MPa on the entire upper disk, E=210000 MPa, nu=0.3.
- Use the existing direct and finite propagated B2 and B tiles. Preserve
  rational geometry and strong C0 elimination. Compare two free-DOF budgets
  near 25k and 60k. Choose counts from the geometry only, before solving.
  Pair counts within 5% between routes, using separate in-plane and axial
  counts. Otherwise report the mismatch. Compare uniform against axial
  grading toward z=12 on both sides, then additionally grade the planar
  grid toward r=R. Keep span counts fixed per route where compatible.
  Use quadratic spacing for grading. Record if matching or rank changes.
  No mortar, weak tie, global cut insertion or change to the saved body.
- Independent reference on the archived SolidCraft STEP. Netgen with
  local sizing on the circular shoulder, quadratic tetrahedra with
  shoulder targets 1.2, 0.75, 0.45 mm. Use a separate cubic check with
  0.75 mm shoulder sizing. Report actual unknowns. Keep the 0.45 mm
  quadratic result as comparator even on disagreement.
- Evaluate 24 equally spaced azimuths offset by 0.37 of a sector at
  (radius/R, z-12 in mm) = (0.82,1.3), (0.82,-1.3), (1.18,-1.3),
  (0.67,3.1), (1.33,-2.7). The first three rings are the near set.
  The last two are reserved spatial checks. Evaluate displacement, full
  stress tensor and von Mises stress at identical points. Report relative
  Euclidean norms over each set (Frobenius for tensors), not componentwise
  division at zeros. No point on the sharp rim or claim about peak stress.
- Check external work against FEM (2%), last budget change (1%), force and
  moment balance (1e-6 normalized), volume error (1e-6) and 8 vs 12 point
  planar quadrature (0.1% work, graded smaller budget). Proposed local
  screening limits are 2% displacement and 10% tensor and von Mises errors
  on both sets. FEM reference needs <=1% work change at the last two sizes
  and vs cubic, and <=5% stress and <=1% displacement differences on both
  sets vs cubic. Unsettled fields remain inconclusive. Record all misses.
  These are exploratory criteria, not owner-approved production tolerances.
