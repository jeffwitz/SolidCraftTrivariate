# Curved bore control and displacement-driven spline crossing

[Protocol](dirichlet-crossing-protocol.md) · [Scripts and replay](../../scripts/experiments/dirichlet_crossing/README.md) · [Cylinders](dirichlet-crossing/cylinders.json) · [Part scores](dirichlet-crossing/metrics.json) · [Tensors](dirichlet-crossing/stresses.npz) · [FEM](dirichlet-crossing/platen-fem.json) · [Direct surface check](dirichlet-crossing/top-fem.json) · [Open gates](../blockers/2026-12-19-dirichlet-crossing.md)

Claim, `fc16c93e`, frozen at `fa4fd436` before measurement. The cylinder
band passes both bonded cases where the single C1 field fails. Both
crossing controls satisfy the kinematic equations but **neither meets all
accuracy gates**. Research only. No change to native geometry or defaults.

## Cylinders: load and support on the active trace

Quarter annulus, plane strain, zero normal displacement on symmetry axes,
outer wall free. Physical Cartesian vector Q2 (214 unknowns), with or without
an additive radial cubic field directed along the rotating radius. It starts
at the bore and tapers with zero first jet halfway from the interface to the
outside. Its interior knot at the material radius has multiplicity three
for a bond (C0), one for the homogeneous control. Four or six additional
scalar modes exploit circular symmetry. This is not the 3D crossing basis.
Pressure and Nitsche terms include **both** fields. For positive outward
radial travel, the conjugate bore traction is minus radial stress. Use
symmetric Nitsche with the same total trace and stress, penalty twice the
largest discrete squared traction norm divided by volume strain work. No
penalty in physical strain energy. This small global eigenproblem is not a
production cut stabilization algorithm. Require SPD after symmetry, check
area and split radial integration by phase even on the immersed control.

Independent reference: per phase set sigma_rr = P − Q/r², sigma_tt = P +
Q/r², u = (1+nu)((1−2nu)Pr+Q/r)/E. Match displacement and radial traction
at the bond. Quarter energy per unit length = −π a u(a) sigma_rr(a)/4.
In-plane stress profile error is the relative discrete Frobenius norm
including shear, 17 angles, 40 interior radial midpoints per phase. Jump
is maximum sampled traction vector gap divided by exact interface traction
magnitude. Bore displacement is maximum sampled relative error; bore load
compares the angular average from raw stresses, not a penalty reaction.

| q9, errors % | Energy | Bore displacement | Bore load | Stress profile | Traction jump | Decision |
|---|---:|---:|---:|---:|---:|---|
| Pressure, bulk | 0.00374 | 0.04596 | 0.629 | 0.785 | — | pass |
| Pressure, band | 0.00162 | 0.02031 | 0.072 | 0.498 | — | pass |
| 10:1, bulk | 2.652 | 0.01939 | 2.445 | 20.383 | 379.361 | fail |
| 10:1, band | 0.000247 | 0.00349 | 0.292 | 0.417 | 2.589 | pass |
| Held out 5:1, bulk | 0.485 | 0.01326 | 0.821 | 8.205 | 201.277 | fail |
| Held out 5:1, band | 0.000696 | 0.00335 | 0.408 | 0.442 | 4.746 | pass |

Same decisions q6. Relative displacement gaps below 1e−14. Pressure
1 MPa gives exact bore travel 9.53333 µm. For 10 µm travel and 10:1,
exact pressure is 2.78707 MPa vs hybrid 2.77892. Held-out 5:1 is close
to the 5% traction limit. No full-tensor continuity requirement at a bond.

![Radial displacement and stress](dirichlet-crossing/rings.png)

## Crossing: same mean does not imply the same boundary condition

[Same paired field, geometry and job except for the top](sketch-offset-crossing.md).
The two enrichments vanish at the load and support. This tests neither
curved 3D supports nor multiple materials in the crossing. Bottom clamped,
top X and Y free. From the archived [STEP P5](opening-bevel-fit.md) under
1 MPa, the common area-mean displacement d = −2U/(p A) = −1.235415760 µm.
Direct surface integration agrees; RMS variation about the mean is 0.650366 µm.

* M: only gᵀu=d, where g is the normalized surface integral of the vertical
  basis. No applied pressure. K u = g R on the free space. Solve with the
  scalar Schur complement R = d/(gᵀ K⁻¹g). The dual load is uniform, so
  this is a global constraint, not pointwise Dirichlet. Each model's own
  former pressure mean reproduces its former coefficients to 3.8e−13
  relative. Scaling back recovers all prior spline pressure probe tensors
  within 2e−8 MPa. At the common FEM mean, P5 under pressure is the correct
  discrete reference by linearity; the spline reactions may differ.
* U: prescribe uz=d at every point by lifting all 630 top vertical trace
  coefficients, eliminating only those components. No pressure. Independent
  NGSolve on the same verified L5 mesh and enrichment, 9644 constrained top
  components, 989443 free, surface RMS error 8.6e−19 mm. The idealization
  is bilateral, not unilateral contact. The FEM load increases 46.41%.
  To instead match the original resultant with uniform travel, scale by
  old force/new force: −0.843788 µm FEM, −0.832979 µm hybrid (each with
  its own original area). This does not recover the old stress distribution.

![Top displacement](dirichlet-crossing/top.png)

Maps show downward motion, sampled on the material face, not the integration
rule; white line at left marks the mean. Hybrid M sampled range 0.332–2.703 µm.

| q9 | Free | Downward N | Energy N mm | Error % (both) | VM A 0.5 / A 1 / B 0.5 / B 1, % |
|---|---:|---:|---:|---:|---|
| M FEM | — | 3066.957 | 1.894484 | — | reference |
| M bulk | 40484 | 3089.277 | 1.908271 | 0.728 | 5.544 / 3.516 / 5.764 / 3.569 |
| M hybrid | 47324 | 3079.945 | 1.902506 | 0.423 | 2.414 / 1.549 / 2.437 / 1.400 |
| U FEM | 989443 | 4490.426 | 2.773771 | — | separate reference |
| U bulk | 39855 | 4554.252 | 2.813197 | 1.421 | 6.863 / 4.772 / 6.803 / 5.143 |
| U hybrid | 46695 | 4548.681 | 2.809756 | 1.297 | 2.826 / 1.976 / 2.835 / 1.950 |

Energy and resultant errors coincide because 2U=dR. Both orders give the
same decisions. M bulk misses both primary lines. M hybrid misses A peak
amplitude (5.185%, threshold 5%) and B end (41.921 mm). U bulk misses
both primary lines and B 1 mm and the 1% energy/reaction gate. U hybrid
also misses that global gate, and selects the wrong A end (42.108 mm).
On A, U FEM left/right maxima 4.448/4.418 MPa vs hybrid 4.485/4.547;
B peak location passes at 0.100 mm. The small A separation is not a
mesh convergence study. No 1 mm locations gated. All 32 decisions checked
from principal stresses. Maximum relative free residual below 4.6e−14,
base-only imbalance below 9e−11, trace error below 3e−16. q6 to q9 changes
below 1.3e−6 energy and 6.2e−4 relative VM. No continuum-peak claim.
