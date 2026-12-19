# Claim freeze: radial control and full crossing under displacement

Freeze before measurement on fc16c93e. No default changes. Two independent
studies. Do not select parameters using the measured stresses.

1. Concentric long cylinders in plane strain, quarter symmetry. Radii
10/15/20 mm, Poisson 0.3. (P) E=2000 MPa, 1 MPa internal pressure;
(D) perfectly bonded E=2000/20000 MPa, common nu, impose +0.01 mm radial
at the bore by symmetric Nitsche, no tangential load. Outer free. Repeat
with middle radius 16 and contrast 5 (held out). Use the Lamé Ar+B/r
solution per material, determined by traction and displacement conditions,
independently of discretization. Compare immersed Cartesian open Q2 (10
intervals per quadrant axis, symmetry strongly, no tiny-support deletion
except zero support) to same plus compact radial cubic splines at bore
and material interface with C0 at material break, smooth cutoff. Normal
trace penalty twice largest discrete normal-stress trace quotient vs
volume energy. Polar composite Gauss q6/q9 split materials, knots and
cell crossings. Require positive definite reduced stiffness, free residual
<1e-8, relative energy and bore displacement errors <=1%, one-sided
stress profile relative L2 <=5%, max sampled displacement and normal
traction mismatch at bond <=1% and 5% of exact interface magnitudes;
check normal boundary reaction from stress separately (5%). Hold out
probe values until solutions, use 17 interior angles and 40 midpoint
radii per phase. No inference to arbitrary cuts, 3D interfaces or THB.

2. Full same crossing and load face as sketch-offset-crossing; reuse its
frozen geometry, masks, two spline spaces, material and orders 6/9. No
pressure RHS in final constrained problem. Keep base fixed, top tangential
components free. Common target d = -2U/(p A) of archived independent STEP
P5 pressure reference (1 MPa). Compare (M) area mean uz=d via one integral
constraint, solved by scalar Schur complement; (U) pointwise constant uz=d
on the flat end by elimination; also report uniform travel for same old
resultant via linear scaling. Verify own-mean replay of pressure solution.
For M use archived P5 as exact discrete comparator by linearity. For U
solve an independent NGSolve FEM with the same prescribed travel on the
same archived L5 mesh and enrichment. Keep old 8896 probe coordinates and
4 lines held out of spline solve (known design, original FEM enrichment
uses coordinates only). Do not use pressure stresses as oracle for U.
Report energy, reaction and all profiles, not just passes. Free residual
and relative balance <1e-8 (include suppressed supports, also report base
alone); mean/trace error <1e-9 relative; energy and reaction errors <=1%,
VM line and amplitude errors <=5%, correct end and <=0.75 mm motion on
both half-mm lines; retain prior 1 mm location exclusion. Sensitivity
<0.2% energy and <2% VM lines. Use original compare.score. Record failures.
No conclusions about local platen contact, other loads or global peaks.
