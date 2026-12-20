# Prescribing travel on a curved all-hex solid: fitted C5-U

Claim, offline. [Frozen protocol](recipe-dirichlet-protocol.md) `a5e7ed10`,
solver `955b4784`, readback `ce860bf7`, [instructions](../../scripts/experiments/recipe_field/README.md#strong-displacement-controls-on-the-fitted-c5-mesh).
This extends [C5-P](recipe-turn-thb.md) and compares only **U to U**. The
full test and the distinct partial-patch check have different purposes.

## What the boundary condition means

J3-R stock, through spline, blind side spline, their crossing, rim round
and entrance bevel; 6,574 unchanged hexahedra, 18,354 oriented interior
face pairs. Same small-strain solid, E = 70,000 MPa, ν = 0.33, entire base
fixed. No body force. Positions are in the local sketch frame.

* P applies −1 MPa times the normal on the planar top T. The mean is
  d = ∫T uz dA / A = −2Estrain / (p A) by virtual work. The P5 FEM gives
  −1.235415760 µm, confirmed directly by [area integration](dirichlet-crossing/top-fem.json).
  Its RMS variation about d is 0.650366 µm. A single constraint on the
  **integral** would recover a uniform load and would not flatten the trace.
* U prescribes this common d pointwise, with no pressure. Leave both
  tangential components free. This is a bilateral support, not unilateral
  contact. The [separate FEM solve](dirichlet-crossing/platen-fem.json)
  imposes the same travel on 9,644 upper normal components; it supplies the
  reference energy, resultant and [Uref tensors](dirichlet-crossing/stresses.npz).
  It is an independent discretization of a slightly different representation,
  not an exact solution. Do not rank against P stresses, the M (mean-only)
  condition or pressure-only SolidCore data.
* The partial test uses only complete top faces whose projected homogeneous
  control hull is on the low-x side of the midpoint between stock extremes.
  The actual support is the union of those faces, **not** a face cut at the
  midpoint. Other top tractions are zero. No redefinition after reading the
  solution. This is an L0 selection test without a matched FEM, not an L3
  accuracy comparison.

## How strong enforcement works

For the admissible selected union S, use an affine trial set of clamped
H¹ vector fields with uz = d on S. Test with fields vanishing on the base
and with vz = 0 on S. The bilinear form is the same linear elastic virtual
work as P. Lift the prescribed components before eliminating them:
Kff uf = ff − Kfc uc. Read reactions from the **unreduced** Ku − f, not a
stress point near the discontinuous change in boundary conditions. Only the
P replay retains the pressure RHS. Under U the external RHS is identically
zero, 2Estrain = d Rz and the support and base resultants oppose. Thus
energy and reaction discrepancies at fixed travel are the same observation.

* Select from exterior incidence and tagged, constant-height faces. Extract
  every nonzero scalar trace column in oriented THB coordinates. Set its
  vertical component only, including shared edge coefficients exactly once.
  Partition of unity supplies the constant polynomial trace. For the
  [affine correction](recipe-field.md), fit the two tangential gradient
  columns **only** from selected edges, then fit the third column from
  residuals at off-plane neighbors. Reuse that stencil in all incident
  cells. Vertical differences along selected edges vanish. The geometric
  interpolation defect has no vertical component on the plane. Consequently
  the correction neither leaks an off-patch coefficient into uz nor suppresses
  the free tangential displacement.
* The two masks use 304 faces / 1,715 columns (L3) and 146 faces / 649
  columns (L0). As a supplemental check, stacking the THB trace coefficients
  gives 3,263 and 1,314 rows respectively. Numerical Gram eigenvalue ranges
  are [1, 6.061] and [1, 5] to displayed precision. Both restrictions have
  full column rank. A zero corrected trace fixes its vertices first, hence
  its affine correction is zero there and on the selected plane. Reject
  missing, conflicting, off-plane or rank-deficient fits.
* Verify the corrected field at q+1 Gauss points per direction per face
  span. Use the directly accumulated squared error about **d** for the
  frozen gate; the `stdev` field of the original solve logs is a one-pass
  difference of nearly equal moments on constant traces. The separate
  `audit.json` uses a centered second pass at order 8 for standard deviations.

## Travel calibration

The new L3 q4 pressure replay uses exactly the adapted stencil of the q4 U
solve. The 1 MPa load gives 3,066.946942 N, 1.894916175 N mm, work mean
−1.235701961 µm and independently integrated mean −1.235701969 µm (q5).
Their relative difference 6.29×10⁻⁹ passes 10⁻⁸. The archived pressure L3 q6
field (original stencil) gives −1.235701772 µm. Linearity with zero other
work permits prescribing that value by multiplying the **entire** common-U
solution by dfit/dFEM. Reaction scales by that factor, energy by its square.
This is not a second FEM comparison. Matching a mean does not match the
old force, distribution of surface tractions or stored energy.

## Uniform travel on the same pressure-graded L3 mesh

49,218 field spans, 373,945 free components after eliminating the 1,715
prescribed vertical coefficients in addition to the base. Same maps,
refinement and selection at both orders. Positive-pivot factorization,
equilibrium and trace checks pass. No traction vector is applied in U.

| Method | Free components | Rz, N (top) | Stored energy, N mm | Difference to U FEM |
|---|---:|---:|---:|---:|
| FEM U | 989,443 | −4490.425627 | 2.773771295 | reference |
| Fitted L3 U, q4 | 373,945 | −4487.822076 | 2.772163061 | 0.05798% |
| Fitted L3 U, q6 | 373,945 | −4487.823032 | 2.772163651 | 0.05796% |

q4/q6 relative change in the reaction is 0.00002131%. The q6 base
reaction is +4487.823032 N. Relative free residual 1.79×10⁻¹⁵, force
imbalance 2.05×10⁻¹⁴ and work discrepancy 7.33×10⁻¹⁵. Maximum affine
gradient defect 7.08×10⁻¹³ or less. q7 surface readback of the q6 field:
RMS vertical discrepancy 2.07×10⁻¹⁹ mm, largest sampled discrepancy below
2×10⁻¹⁸ mm. In-plane slip reaches 0.334 µm. The full solve confirms
uniformity **without** an artificial tangential clamp. The q6 assembly
including preparation took 412 s and the solve 95 s during concurrent
builds. Peak process memory below 10 GiB. Not a controlled timing study.

For **the archived fitted pressure field's own area mean**, multiply the
q6 U solution by 1.0002315108892263. The resulting reaction is
−4488.862012 N and the strain energy 2.773447372 N mm. The common-FEM
comparison above deliberately uses the same d instead of that rescaling.

## Stress readback and gates

[Recorded displacement and stress data](recipe-dirichlet/) · [metrics](recipe-dirichlet/metrics.json).
All frozen gates pass on **these** controls. U fields read at 8,896 archived
positions (2,224 per line), one inverse each, largest residual 8.13×10⁻¹⁴ mm.
VM is the relative Euclidean difference of the full unshifted von Mises
vectors, normalized by Uref. Tensor uses all stress components. The same
geometry hierarchy was selected for P, not optimized from these values.

| Line / mm | Native immersed q9 VM % | Hybrid q9 VM % | Fitted q6 VM % | Fitted tensor % | FEM / fitted peak MPa | Peak distance mm |
|---|---:|---:|---:|---:|---:|---:|
| A / 0.50 | 1.2730 | 0.8636 | 0.5825 | 1.0405 | 4.4478 / 4.4456 | 0 |
| A / 1.00 | 1.1696 | 0.9085 | 0.6264 | 1.2838 | 3.4564 / 3.4658 | 0.06439 |
| B / 0.50 | 1.2151 | 0.7835 | 0.5978 | 1.0150 | 4.4406 / 4.4401 | 0 |
| B / 1.00 | 1.2142 | 0.8618 | 0.6634 | 1.0869 | 3.4089 / 3.4193 | 0 |

Both primary locations coincide with the corresponding discrete FEM maxima
(limit 0.15 mm). The four differences are below 3%; maximum VM change q4 to
q6 is 0.0000713% (limit 0.5%). Reaction passes 1% and changes less than 0.1%
between quadratures. Positive factorization, force balance, prescribed work,
clamp and sliding checks all pass. This does **not** locate a continuum peak
or qualify stresses at the transition from sliding restraint to free fillet.
The earlier pressure peak miss remains a miss. The [native and hybrid controls](native-offset-thb.md)
use 81,467 and 88,307 free components and yield reaction differences of
0.9707% and 0.9691%. The fitted differences here are smaller at much higher
dimension, not evidence for a win per degree of freedom or time. No B-rep U
result is assumed from the P campaign.

## Local verification, deliberately not a matched comparison

Prescribed area 1486.053137 mm², 48.454% of the plateau. The rest comprises
158 faces covering 1580.893874 mm². The selected mean is −1.235415760 µm,
the RMS discrepancy 2.20×10⁻¹⁹ mm or less, maximum sampled discrepancy
below 1.74×10⁻¹⁸ mm. Selected in-plane slip reaches 0.482 µm. On the
unselected area, mean uz = −0.396258 µm and spatial standard deviation
0.351657 µm: the entire plateau was **not** tied to the actuator.
With 168,116 free components, the fitted partial solve yields −2862.200168 N
at the actuator, +2862.200168 N at the clamp, 1.768003598 N mm stored energy,
relative imbalance 3.73×10⁻¹⁵ or less. Neither an exact half-plane selection
nor a case of contact. The independent two-macro tests include constant
uniaxial strain with analytic side tractions, free neighbors at unequal
levels, rational weights, rank loss and an invalid nonplanar face. This is
not a general qualification for arbitrary user-defined supports.

Supplemental q8 samples on the unselected part range from −1.23023 to
+0.11621 µm in uz. The latter is a small local uplift, not an extremum
bound or a statement about unilateral contact. The other independent
observations include the old L3 P field's integrated vs work mean (relative
1.54×10⁻¹² or less) and a direct q8 evaluation after rescaling the entire
U6 vector to that mean (target error below 2×10⁻¹⁸ mm).

[Solver records, displacement vectors and four unaveraged lines](recipe-dirichlet/)
· [graded trace and pressure audit](recipe-dirichlet/audit.json)
· [frozen gate replay](recipe-dirichlet/metrics.json).
