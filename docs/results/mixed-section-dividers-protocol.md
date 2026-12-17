# Claim protocol · cancelling inner section dividers

Freeze on 067096eb, before implementing the change. Question: on the
existing direct mixed plan, can a positive cover of the same material
reduce the number of univariate quadrature stations without changing
physical moments, support qualification or displacement?

* Use the archived [two histories](mixed-physical-protocol.md), the same
  job and both grids of that protocol. Keep the original partial route
  and its full-leaf shortcut as the control. Use identical input,
  physical frame, masks and section order. Compare all 125 moments on
  every leaf (max absolute difference normalised by leaf volume <=1e-10),
  relative force vector, area and volume differences <=1e-10, identical
  active support sites, extension sparsity and free counts. Compare
  energies, displacement coefficients, displacement and tensor stress at
  the original direct probes (relative Euclidean differences <=1e-8).
  Require relative equilibrium and projected residual <=1e-8. Also check
  the compact route without the full-leaf shortcut. Keep failures.
* Count sweep and angular panels across all visited levels. A work
  reduction requires fewer stations on each rounded grid and no increase
  on either plain grid. Keep the number of full leaves at least unchanged.
  Record process peak RSS and wall time (including reading the same
  native section stream, cover construction, assembly and solve) in
  separate single-thread processes for each arm on the rounded case.
  Timings are descriptive, with no speed or memory claim. Exclude native
  history replay common to both arms, record it separately.
* Development uses the analytic moving divider in the
  [proposal](../plans/2026-12-17-immersed-sweep-design.md) and 50
  transformed boxes, including a partial join, generated with seed
  0x4ac14a2c. Hold out 10 more transformed boxes with seed 0xa1d3f72c
  until implementation commit. Include a curved divider, reversed
  ordering of input pieces, orientation by proper axis permutations,
  translations and rescaling. Compare all unit-cell powers independently
  to the closed-form box rule to 1e-10 leaf volumes. Preserve narrow
  gaps and distinct region labels, including an incomplete junction.
  No conclusion on peak resolution, disconnected-support enrichment,
  general U-spline admission or a different class of intersection.
