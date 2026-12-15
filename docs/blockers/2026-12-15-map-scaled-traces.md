# Map-driven stabilization still misses the loaded-face check

Two general trials followed the [earlier failure](2026-12-15-crossed-load-residual.md).
The [map rule and commands](../capabilities/automatic-q2-continuity.md#map-driven-transverse-trial)
use neither a feature identity nor the diagnostic point to select cells.
The 50 flagged interfaces were selected from Jacobians. The alternative
degree rule marked 50 axes independently. Both rules use the earlier
two-order collapse trigger. These are engineering counterexamples on one
study, not a population estimate. All stress columns are in MPa.

| Options added to --smooth --rails --balance 1 | Volume order | Free displacement DOFs | Auxiliary variables | Largest sampled VM jump | Center traction defect |
|---|---:|---:|---:|---:|---:|
| none, previous branch | 12 | 29112 | 0 | 305.17 | 0.042 |
| --mixed | 12 | 29112 | 1830 | 2.450 | 0.313 |
| --mixed --enrich | 12 | 29883 | 1830 | 2.634 | 0.432 |
| --mixed --native | 8 | 16881 | 1392 | 0.967 | 0.921 |
| --mixed --native --enrich | 8 | 17346 | 1392 | 0.965 | 1.438 |

The mixed system resolves the earlier algebraic issue with large penalty
coefficients. The two q12 systems pass both algebraic residual checks.
They fail the existing 0.1 MPa local stress gate. At the center of the
loaded box, q12 gives 2.460 and 2.438 MPa von Mises respectively. With
the corresponding five artificial displacement boundaries, the independent
quadratic brick solve (R=2 mm, seven per axis) gives 2.063 and 2.064.
The same discrepancy is present at q8. The brick results are conditional.
An invertible change of basis alone cannot improve a converged discrete
solution. The mixed equations also change the jump weight. Normal degree
elevation adds approximation freedom but did not recover local accuracy.

The largest q12 mixed jump occurs on an interface with inverse normal
thickness amplification around 104000 on one side and 1 on the other.
At the failed load probe the adjacent chart is compressed in a direction
transverse to an internal interface distinct from the loaded face normal.
Next isolate coupling of the two trace spaces at their shared edge using
a manufactured load with known stress. Compare a compatible two-direction
enrichment with the current one-direction rule before selecting any default.
Do not tune the threshold to these cells. No owner decision requested.

Runs were made during development of e3bc732b on 48a751b0. The final
tests on e3bc732b passed with unittest discovery for test_affine_space,
test_trace_jets and test_trace_submodel (19 tests). Inputs, results,
solver logs and diagnostic outputs are in the local archive
`~/solidcraft-artifacts/map-scaled-traces-e3bc732b/`. No desktop change.
