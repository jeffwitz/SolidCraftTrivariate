# Claim freeze: transverse THB on native first-jet wall pairs

Before any new mechanical measurement on ac8e9af4. Known single bevelled R2
crossing and [previous held-out sets, boundary data, geometry, material,
FEM, immersed reference, hashes and gates](full-jet-crossing-protocol.md).
Use the independent eight-mode quotient arm as base, not its coefficients
of displacement. Keep the 990 cells, 2190 contacts, physical C1 space,
pressure and clamp. No training on station locations or stresses. Existing
scores known, no blind extrapolation. Geometry and dimensions inspected.

Use the original geometric Q2 pilot count 21, five masks (98,215,86,99,98
marked parents), no solution input. Transfer by native transverse panel
centres, requiring marked ancestry. Only regular, polynomial pairs with
common section independent of their last coordinate, affine sweep, constant
physical axial meeting plane, and exactly one common exposed side in the
second parameter. See mark_wall.py; mark.json digest
24981d00b9de0da8524e75d2603bfb0f21b5fa75dda6264cb54f6307bcb250f3.
Use its 90 joins and 160 cells, including overlaps. Native parameter Q2
THB starting at 4x4; zero value and first jets at transverse sides except
that free wall. Two axial Hermite lifts per function: shared unit value
and unit physical derivative, double zeros at far ends. No change on the
other cells, no Cartesian field, no small-cut filtering. This is additive
THB over the fixed global basis, not truncation of the signed base itself.

Run base, wall seed, one and two dyadic refinements. Choose two as nearest
to the published 65970 free components by geometric count (70968 vs 42984
and 101460). Before service, test nested transfers and local approximation
on a separate curved extruded wall with an analytic nonpolynomial target.
Refuse if witness error fails to decrease, rank fails, transfer defect >1e-10
or extra functions violate the prescribed boundary jets. Recover lower spaces
by Galerkin restriction from the finest. Compare energy gain to half the
squared correction in the fine stiffness metric, relative to total energy
within 1e-7; monotonically nondecreasing to the same tolerance. Two common
integration passes: tensor Gauss 6/8 per finest leaf prism of enriched cells,
10/14 on unchanged cells and load 16. High order primary. Require positive
interior determinants; finite solutions, residual and imbalance <1e-8;
area and volume errors <=0.1%, half work error <=1% vs P5. Same 8896 XYZ,
VM relative L2 and peak errors <=5% on all four lines; correct dominant end
and motion <=0.75 mm on both half-mm lines. A 1 mm position reserved.
Coordinate and displacement gaps <=1e-7 mm, tensor and traction jumps <=1e-5
MPa on 4x4 native traces. Check internal leaf continuity by nested spline
construction and a separate one-sided seam test. Require order sensitivity
<0.2% energy and <2% VM lines. Retain all failed gates, no tuning. Not an
accuracy or convergence claim outside this known load and these lines.
