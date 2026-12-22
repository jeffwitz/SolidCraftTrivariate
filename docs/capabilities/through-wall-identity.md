# Through-wall identity across edits

Kind: Capability. Reuse the current [typed cuts](through-cut-untreated-parent.md)
and [compiled sweeps](canonical-sweeps.md), not the archived input family.

* Within the same native feature UUID, `through_wall_regions(operation, entity)`
  resolves **all** current `through_wall` pieces for one authored curve. It
  refuses missing or ambiguous keys. Never use a parent index, nearest
  cylinder, display label or face order. Re-resolve on each revision.
* `edit_through_circle(operation, entity, centre, radius)` is for typed
  through circles, not arbitrary recipe curves. Keep the whole source
  record, update only quantized section dimensions and replay all later
  operations before commit. Respect existing geometric and rebuild guards.
  Refuse empty IDs, conflicting operation IDs, stale keys, infeasible cuts
  and failed replays without changing the prior snapshot. Cached typed cuts
  require the stored feature and operation/entity pair to select the same
  nonempty set of through regions. A contact surface is not a wall.
* When replacing a compiled local cavity or a cut with a selected rim,
  compare the wall feature/operation/entity sets. A through-to-blind change
  may change the role but must retain the sources. A full, unbound sweep
  replacement can change its definition; an old key then no longer resolves.
* Exact identity, no geometric tolerance. Geometry and regularity follow
  each existing constructor on quantized inputs. No solver, host face
  matching, STEP name persistence or condition transfer is inferred.

`cargo test --release --locked --offline --test bore_identity` uses the
translated rectangular example from `248f694d` in today's representation,
50 seeded edits and quarter-turned scaled copies, cyclic and reversed
outlines, exact radial checks after resolution, a competing cut and
reopening. Both source-substitution tests failed on `03063c08`.
