# Compact pocket stiffness on two native witnesses

Frozen [reception protocol](../reviews/compact-pocket-singular/protocol.md), commit
67c0a73f.
Exact [admissibility and reproduction](../reviews/compact-pocket-singular/README.md).

The native feature with the 8 mm top face has 5 parents, 9 cells, 123 scalar
coefficients and 294 free vector coefficients. Duffy q8 and q12 give energies
0.0353849738843 and 0.0353849707709 N·mm. Relative force imbalance and
residual at q12 are 1.03e-15 and 4.54e-15. All nine span certificates passed.

## Same physical pocket, two fillings

| Refinement | Free DOFs, compact | Free DOFs, regular | Compliance, compact (N·mm) | Compliance, regular (N·mm) | Relative difference |
|---:|---:|---:|---:|---:|---:|
| 1 | 294 | 390 | 0.000748178367 | 0.000749674397 | 0.19956% |
| 2 | 2028 | 2796 | 0.000757114343 | 0.000757717551 | 0.07961% |
| 4 | 15000 | 21144 | 0.000760281813 | 0.000760386867 | 0.01382% |

These are independent discrete spaces under uniform refinement. Each solve used
q8 and the same analytic loading, a resultant of −(48−4π) N along z.
The relative solution residual stayed below 2.4e-14 and relative force
imbalance below 4.5e-15. The trend covers these three levels on this solid.
The regular model here has 13 original spans, independent of the 34-cell
conforming view for the off-center regular history in the separate reception.

At r1 on the matched compact body the q8→q12 relative compliance change with
Duffy was 1.97e-6 (gate 1e-5). The stiffness is more sensitive. Relative
Frobenius differences from the Duffy q12 matrix were 2.65e-2 for tensor q8,
1.28e-2 for tensor q12, and 2.63e-4 for Duffy q8. As an additional diagnostic,
Duffy q12→q16 and q16→q20 differed by 3.35e-6 and 4.29e-8. These are
quadrature differences, not estimates of the physical discretization error.

[Machine-readable comparison](../reviews/compact-pocket-singular/comparison.json)
and [body, job, certificates and field archive](../reviews/compact-pocket-singular/reception.zip).
