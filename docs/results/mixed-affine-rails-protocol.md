# Claim protocol · straight rails on the direct sweep

Freeze on 31fc9dc0. Retain the 80 [ideal volume misses](mixed-physical.md).
Test whether reproducing affine graphs before constructing the mixed cells
removes this discrepancy. Do not change the angular integration, original
profile tolerance, tests against fitted volumes or the legacy builder.

* Development uses the 50 and 10 previously seen diamond pairs of the
  [physical protocol](mixed-physical-protocol.md), the original two
  histories, and the two circular orientations. Reserve ten **new** pairs
  with initial state 0x7d062c5e, the same LCG and reserved transformations.
  Do not run these until committing the implementation.
* For every diamond require exact equality of the rational and pi
  coefficients of the unsplit integral. Use the independent section
  inclusion-exclusion formula in tests/mixed_sweep.rs. For the perimeter
  round at scale s subtract (460/3 − 38 pi) s³ from that expression.
  Require relative numerical volume error <=1e-10 against this ideal too.
  Circles and authored curved splines retain their prior fitted checks.
* Repeat all partition gates on both grids as in the
  [partial study](mixed-partial-protocol.md), including mechanical
  tests on both histories and on the first rounded member of each
  ten-pair series. Keep the same 4096 element budget. Exercise reversed
  projection and nonuniform weights, non-collinearity, conflicting
  floor pins and non-monotone controls separately. No wider class,
  convergence, runtime or global accuracy claim.
