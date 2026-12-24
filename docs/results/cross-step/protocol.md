# Bore crossing a pad edge · offline protocol

Freeze mechanics after the host and native geometry checks. Base 188691772.
Use these [SolidCraft operations](../../../scripts/experiments/strong_fem/crossing.json)
only. Develop on diameter, reserve chord as an internal mechanical repeat.
Both geometries are known. The latter cuts off a circular segment with
a 3 mm offset and 5 mm radius. No coverage or production claim.

- Build from the three operations. Require one valid solid per side,
  zero measured Boolean differences, matching boxes and relative volume
  within 1e-6. Check actual native side orientation, regularity and rational
  circle identity. Require compatible restrictions on the entire contact,
  including the two intersections, common edges and corner values.
- Clamp x=0 on the stock. Apply 1 MPa towards -Z to the remaining boss
  top only. Check area and wrench analytically with the removed circular
  segment. Use E=210000 MPa and nu=0.3. Independently mesh the actual
  host STEP twice with cubic tetrahedra. Use bulk targets 5 and 4 mm,
  probe targets 1.25 and 0.85 mm, rim targets 1.5 and 1 mm as implemented
  in [cross_sites](../../../scripts/experiments/strong_fem/cross_sites.py).
  Retain the five groups of physical probes fixed there. No edge peaks.
- Use rational Q2 traces on regular untrimmed spans. Base uniform n=2,3,4
  per direction. Keep lower cuts fixed. Restrict to the upper footprint
  and bisect the first and last intervals of each upper axis. Use n
  thickness elements on each level, quadratic grading towards the joint.
  Check n=4 with eight versus twelve planar Gauss points, four axial.
  At n=4 also compare a matching control extending the same upper cuts
  through the base. Report any incompatibility. No fallback.
- Require the independent FEM pair to agree within 1% in work and
  displacement and 5% in stress tensor and von Mises per group. Compare
  the final nested solve against the finer STEP FEM. Require <=2% work
  and displacement gaps, <=10% tensor and von Mises by relative aggregate
  norms per group. Require <=1% final work change, <=0.1% quadrature
  change and <=1e-6 relative IGA volume, loaded area, applied force and
  moment, equilibrium and residual. Report actual FE volume and wrench
  separately as curved mesh diagnostics. Check rigid modes and affine
  energies. Report trace width, depth and diagonally scaled condition.
  Keep all misses. The aligned control cannot replace a failed gate.
