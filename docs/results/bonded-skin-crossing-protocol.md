# Claim freeze — bonded offset skin under the identical uniform travel

Freeze before measurement on 97745200. One previously studied bevelled
crossing, no blind-design inference. Use opening-bevel-fit inputs and
checksums. Prescribe exactly the U condition of dirichlet-crossing, not
its M condition: all components zero at bottom, only uz at the flat top
fixed at −0.001235415760227482 mm, horizontal free, no applied loads or
contact. E=2000 MPa in the skin, 500 MPa core, nu=0.30 both. Synthetic
isotropic contrast, not calibrated print data. Perfect bond. Common skin
= remaining solid inside the union of both outward sketch offsets 0.75 mm
extruded as the tools (extend blind floor 0.75 mm). Shared cubic spline
interpolation of normal samples, shared joint normals. No stock skin, no
rounding of the material floor, no claim of metric distance near seams,
bevel or intersections. Keep original chamfer and R2 in both solids.

Independent conforming Gmsh STEP fragmentation and NGSolve continuous P2
FEM, two mesh sizes, fine primary. Reuse earlier curvature orientation
screen. Aim at 0.50/0.35 mm near lateral turns, 4.5/3.6 mm remote; allow
geometry-only sizing adjustments for meshing or memory, record them. Require
positive volumes, total and top area within 0.1%, skin volume within 1%
of sketch quadrature, same assigned material at every probe, mean and RMS
vertical travel within 1e-9 relative. Report coarse/fine differences; if
energy changes >1% or VM profiles >5%, mark comparison unresolved. No old
pressure or homogeneous tensors as oracle. Do not mix solutions and meshes.

Paired spline experiment: same physical Q2 bulk, masks and q6/q9 as
sketch-offset-crossing, compute phase energies by separate cubature. Compare
bulk alone and two compact cubic turn sleeves spanning twice the skin width
on sketch-to-offset rays, repeated knot (C0) at bond, zero first jets at
artificial ports including sketch joint, same angular and axial controls
as previous bands. Keep sleeve domains clear of competing material fronts.
No tuning against results. Require sampled positive sleeve orientation,
relative free residual and net imbalance <1e-8, reaction and half-work
errors <=1%, q sensitivity <0.2% energy and <2% VM lines. Score independent
raw stresses at all 8896 old coordinates using wall_fem/compare.score:
L2 VM and peak errors <=5%, correct end and <=0.75 mm motion at 0.5 mm;
1 mm locations reserved. Coordinates and tensors held out of extraction
and solve, no missing probes. Report sampled one-sided displacement and
traction mismatches on both sleeve interfaces (not full stress continuity),
require gaps <=1e-7 mm and relative traction RMS <=5% of mean-side RMS
there for a local pass. No other-wall guarantee, no convergence claim,
no assertion of fully fitted U-splines or THB. Keep failed gates failed.
