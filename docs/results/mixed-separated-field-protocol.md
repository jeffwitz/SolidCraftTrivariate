# Claim protocol · independent coefficients across a slot

Freeze on 659d7f4f before constructing or solving the separated systems.
The connectivity counts are already known. Test whether the enrichment
can remove a spurious load path and remain usable on the two typed cuts.

* Independent control. Two unit-height bars of unit x width, separated
  through their height at y in (a,b), both clamped at z=0. Apply unit
  compressive pressure to the left top only. E=1000, Poisson ratio zero.
  Exact displacement is (0,0,−z/E) on the left and zero on the right.
  Energy is a/(2E). On a four-interval grid take a=9/20, b=11/20.
  Repeat with the central THB band and with five intervals so a single
  leaf can contain both materials. Test the corresponding transformed
  and scaled bars on 50 cases from 0xc36a2609, then ten held-out cases
  from 0x150aed8f after the implementation commit. Require relative
  energy and local cardinal displacement errors below 1e-8, measuring
  against the maximum imposed scale H/E. Retain the shared-column
  result as a negative control for the nominal four-interval case.
* On the [two known histories](mixed-support-connectivity.md), use the
  partial route, unchanged archived job, n=9 and the same two masks.
  Do not remove any disconnected copy to satisfy a numerical threshold.
  Require per-leaf recomposition of all 125 moments and the end load
  to within 1e-10 of the full leaf volume and face area respectively.
  Require affine reproduction by any extension to 1e-10 in grid units,
  residual and force imbalance below 1e-8 and positive strain energy.
  Retain every refusal. Report vector free degrees of freedom and
  energies alongside the original solution on the same grid. The
  extended spaces need not be nested. No field error or speed claim on
  these geometries. Do not select parameters using their energies.
