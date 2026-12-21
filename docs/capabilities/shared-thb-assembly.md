# Shared fitted THB assembly

Kind: Capability. Engineering reception plan, before any new measurements.
Stack on [oriented correspondence](crossing-connectivity.md). No speed,
convergence, accuracy or coverage claim. Preserve all failed stress gates.
No change to the CAD construction, native format, targets, quadrature,
marking rule or factorization. No reuse of solutions, material certificates,
THB marks or geometry across jobs. Not an immersed study.

## Admission and dependencies

Use the explicit, opt-in shared [fitted profile](linked-thb.md) only.
Every solve still replays the revision, checks stored maps, rebuilds the
space, imposes the actual support and recomputes any adaptive marks.
The geometry and accepted closed-cell maps meet the original contract.

* Reuse the symbolic upper block assembly only under the same ordered
  discrete support. A contact-graph match alone does not qualify it.
* Reuse a local integrated gradient product only when the complete numerical
  inputs agree, including quadrature, subspan, chart, actual field extraction,
  affine correction and its neighbouring stencil. The partition-of-unity and
  affine checks must still apply. Keep the end load separate. Linear isotropic
  material or direction changes need no new geometry quadrature at fixed space.
* Share only disposable derived data in a bounded private local cache with
  implementation invalidation, corruption veto and atomic publication. No
  executable object serialization, untrusted model cache path, data in the CAD
  file, second atlas, new public schema or change to the default solve.
* Always scatter into the current numbering. Rebuild on mismatch. Preserve
  actual relative residual, reaction, energy, area, volume and jump checks.
  Refuse invalid inputs, even after a successful previous solve.

## Gates

- Use `elastic.assemble` without a cache as the numerical regression oracle.
  Check upper block indices, pointers and every coefficient, force, area,
  volume and affine diagnostics; require exact array equality for the same
  arithmetic and reduction order on this installation. Compare displacement
  coefficients and reaction/energy against a fresh solve (relative norm
  <= 1e-9, residual and imbalance < 1e-8). Keep independent affine virtual
  work and resultant tests, not just self-comparisons.
- At least 50 seeded transformed rational/affine pairs. Include material,
  load, level, quadrature and numbering changes, moving a neighbour without
  changing the shared element, changed supports and failed cache writes or
  altered data. A corrupted entry must not be used. Keep negative controls.
- Five exposed shared desktop revisions in the preceding diagnostic. For
  complete L0 Gauss 4, start at nominal, then depth 39, height 51, radius 2.1
  and bevel 0.30 independently against nominal. Compare **actual** local
  misses, graph validity, matrix, load and mechanics against cold assembly.
  Do not assume the oriented contraction permits a scatter plan hit or that
  identical maps necessarily imply hits. Also exercise a repeated nominal
  study with changed material and load. Include locally refined controls at
  higher levels. Do not extrapolate L0 counts to adaptive L3. No new timing
  comparison or decision to change the desktop default on this evidence.
