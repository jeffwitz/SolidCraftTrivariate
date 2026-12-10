# G+Smo elasticity after a native opening chamfer

The witness replays a 12 × 16 × 5 mm extrusion, an axial radius-2 mm
bore and an opening chamfer with two 0.25 mm setbacks. The four original
parents have degrees (4,2,1) or (2,4,1). Each carries two axial spans.
The closed-span native Jacobian certificate passed on all eight cells.
The area loaded by the three-component traction is the trimmed top cap.
The input job fixes all bottom-face displacements.

| Displacement space | Scalar / free vector DOFs | Energy q8 (N·mm) | Energy q16 | Energy q24 |
|---|---:|---:|---:|---:|
| Polynomial Q2, C0 at every knot | 120 / 288 | 0.040876966956 | 0.040876941140 | 0.040876941140 |
| Original rational basis per parent | 144 / 288 | 0.039805525487 | 0.039805528856 | 0.039805528856 |

The two rows use different trial spaces. Force resultants at q16 are
(61.633490517, −105.657412315, 422.629649259) N. Every relative free
system residual is below 2e−14. The same 50 generated rotated, translated
and scaled two-parent elasticity cases were run in each mode in addition
to the existing 50 rational Q2 cases. Partial, missing and incompatible
interfaces were refused with previous result bytes preserved.

[Commands and scope](../../capabilities/gismo-elasticity-job.md) ·
[Observed numerical results](observed.json)
