# U0-S — Opt-in station solids

Owner approval: the 22 December Astra brief and explicit go-ahead after
review. Applies to this stack, not a replacement of any existing engine.

* Permit one additive `station_solid_v1` design inside `native_feature_v1`.
  Keep the complete recipe and exactly one canonical native volume. Recompile
  and compare on read. No new body or job format. Respect U0-E and U0-R.
* Keep rational constructions exact on the input lattice, including quarter
  turns. For long path chains only, permit one common transport matrix
  rounding with certified deviation at most `APPROX/100`. Separately bound
  the path error from the requested design by `APPROX/2`. Never round final
  volume controls. Audit the stored result, including global separation.
* No triangulation. Permit local n-quad fans in the new section planner.
  Require strict positive closed-span Jacobians. D4 is unchanged elsewhere.
  Keep distortion and deferred analysis separate from geometric admission.
* Loft means successive parallel sections, not arbitrary boundary filling.
* Review branches only, no integration into main. No host change or claim of
  solver readiness. No reserve lots unless all five gates pass.

## Subsequent owner approval · 22 December 2026

After the report, the owner explicitly authorized merging #281 and #287–#292
into `main` on `origin`. This supersedes only the review-branch hold above.
The failed one-shell gate, incomplete controls, reserve restriction and
separate host and analysis decisions stand. See the [integration record](../STATUS.md).
