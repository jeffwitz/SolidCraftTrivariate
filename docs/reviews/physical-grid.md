# Crossed solid on an independent physical grid

Engineering reception of the [offline physical spline](../capabilities/physical-grid.md).
The source is the [original crossed cut study](../blockers/2026-12-15-crossed-load-residual.md)
with feature digest 64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81.
The alternative is the [bounded transition](../capabilities/tip-transition.md)
of the same material. Neither model is changed during the solve.

## Failure retained

The previous bounded transition at q12 gave 1196.966 MPa at a display
sample. Direct differentiation of the saved rational coefficients at
50-digit working precision recovered that value. At the two exact points
below the one-sided fitted values reached 4590.777 and 6344.750 MPa.
A face-interior jump screen missed them. One-sided displacement agreement
can coexist with a very large gradient mismatch on a compressed chart.
Do not use the bounded fitted trial for design.

## Checks on the assembled field

One material (70000 MPa, Poisson ratio 0.33), base clamped, end under
−1 MPa in Z. All three solves use a 13 × 21 × 13 background grid and
14316 free vector components. The 86 parents supply 622 temporary domains.
Use the capability commands with D=primary and repeat q12 with D=other.
Append other/grid21q12.json to the list after --compare.

| Trial | Energy N mm | Largest VM difference MPa | Largest tensor difference MPa |
|---|---:|---:|---:|
| Original q12 | 1.753710289 | reference | reference |
| Original q9 | 1.753640758 | 0.02847 | 0.05290 |
| Alternative q12 | 1.753710298 | 0.000752 | 0.001547 |

Differences are absolute on the original 213346 VTU points, using the
Frobenius norm for stress tensors. The q12 export matches direct evaluation
to 2e−15 MPa in von Mises. An early extension using a single nearest
occupied donor changed a row between q9 and q12, giving a 1.15 MPa tensor
difference. The final extension combines all nearest strong stencils.
The 50 uniaxial cases, polynomial reproduction and symmetric extension
regression are in test_physical_grid.py.

Original q12 has projected residual 3.71e−14, applied Z force −3066.947842 N
and reaction +3066.947842 N. On 1258 paired faces with 12 × 12 samples per
face the largest tensor jump is 1.74e−13 MPa or less. Edge and corner
probes include offsets down to zero. At (−13.065756,−24.2,49.6) and
(20.749158,−24.2,49.6) mm, direct physical von Mises is 1.52505 and
1.59297 MPa. The display maximum of 7.14047 MPa occurs elsewhere,
at (29.5962,−19.4705,32.6675) mm. No averaging, stress cutoff or
post-processing correction was applied.

## Local check and limits

Run physical_grid_check.py primary grid21q12 --center -13 -13 50 with
scikit-fem 12.0.2. The [existing screen](../capabilities/automatic-q2-continuity.md#local-stress-acceptance-diagnostic)
passes. At depths 0 and 0.1 mm the candidate gives 1.93643 and 1.91615 MPa.
The 7-brick, 2 mm radius physical submodel gives 1.95602 and 1.92978 MPa.
The candidate traction error there is 0.07308 MPa. The comparison is
conditional on the transferred displacements. Over the whole loaded end
the 8 × 8 screen gives 0.10345 MPa RMS and 0.740 MPa at its worst sample.
The 0.1 MPa criterion applies to the specified local test only.
No global error bound or converged stress maximum follows.

The same solver without code changes also ran on the five-parent tutorial
pocket and four-parent chamfer with count 10, q8 and a −1 MPa end load.
The maximum tensor jumps on 24 and 18 interfaces were below 1.4e−14 MPa.
These are smoke checks. They do not qualify the true peaks at corners.

The local archive under ~/solidcraft-artifacts/physical-grid-c1/ retains
the input models, coefficients, checks, VTU, FieldCraft study and digests.
The FieldCraft CLI reopened the embedded study and the desktop displayed
the point von Mises range up to 7.140 MPa.
