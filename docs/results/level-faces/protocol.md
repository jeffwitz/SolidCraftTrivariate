# Partial level faces · offline claim protocol

Freeze mechanics after the geometry audit, before any solve. The
[two SolidCraft recipes](../../../scripts/experiments/strong_fem/levels.json)
use the same 48 × 32 stock plan. Develop on a blind rectangular pocket,
reserve the raised boss as a second mechanical check. Both dimensions
and geometry are known. No population inference. Keep every failure.

- Build the native solid from the operations in integer mm. Require one
  valid solid on each side, matching boxes, relative volume within 1e-6,
  zero measured Boolean differences, correct native incidence, regular
  parents and positive orientation. No geometric change for analysis.
- Rectangular contacts with parallel axes only. Restrict the bottom
  Q2 trace to each nested upper Q2 element exactly in both tangential
  directions. Require common edge/corner identities, affine reproduction,
  local support, preservation of every coarse mode and compatible clamp.
  Audit rigid motions and constant strain energy on the assembled body.
  Retain the prior displacement elimination. No weak tie.
- Clamp x=0 on the whole part. Apply 1 MPa towards -Z on only the pocket
  floor or the boss top. Check 252 N and the moment from the footprint
  centroid. Use E=210000 MPa and nu=0.3. Independently mesh the actual
  host STEP with cubic tetrahedra. Use bulk targets 5 and 4 mm, probe
  targets 1.25 and 0.85 mm, rim edge targets 1.5 and 1 mm respectively.
  Check the first against the second before interpretation.
- For each tool side take 0.217, 0.463 and 0.781 of its length. Sample
  2.13 mm towards the upper material, at 1.37 mm below and above the
  level change, and 2.13 mm the other way at 1.37 mm below. Report
  each group separately. No singular-edge samples. Compare norms of
  concatenated fields. Require reference sensitivity <=1% work and
  displacement and <=5% full stress and von Mises per group.
- Uniform base 12 × 8, 18 × 12 and 24 × 16 with 2, 3 and 4 elements
  per height respectively, graded quadratically towards the joint.
  Upper cuts include base cuts inside each patch, tool edges and cuts
  0.5 mm to either side of the tool edges. The aligned control at the
  last level extends these lines throughout the base as well. Compare
  both to the same finer FEM. Check 4 versus 6 planar Gauss points at
  the final nested level. Count full free unknowns, trace width, support,
  dependency depth, and diagonally scaled clamped condition estimate.
- Require final nested work and displacement gaps <=2%, stress and von
  Mises <=10%, work change from the preceding level <=1%, quadrature
  change <=0.1%, relative volume, applied wrench, force, moment and
  solve residual <=1e-6. Report the aligned comparison without replacing
  a failed result. No time, peak, rate or production qualification.
