# Locked section replay — P4 in memory

**Capability, explicit library operation only.** A successful polygonal
[search](section-search.md) returns a sealed `Realization`. It owns the
normalized sketch with source identities, the actual ordered split contours,
cuts and designated sites passed to the single L1 closure, the proposal kind,
the certified grade and the two planar interval grids per parent plus the
common axial subdivision. No trial number is replayed. A grade, a new
geometry-only input or a body does not manufacture this handle.

## Operation

`selected.realization.edit(previous, current, edited)` accepts the complete
old and edited definitions and the actual current native body. Allow height
changes and orientation-preserving planar similarities that pass the
original integer-polygon and lattice intake, including equivalent cyclic
starts with identities attached. Require the same normalized sketch, wall
and operation identities, order, attributes and source metadata. Do not
move a guide relative to its wall, alter a feature, accept a shift of one
hole or introduce a blind depth. No general shape-edit claim.

First replay the old recipe through the recorded arrangement and refinement.
Demand exact body equality, including parent data and all incidence. Replay
the edited definition by the same closure, re-evaluating the metric at the
new height. Skip proposal generation, slide search and grid minimization.
Require D8 on the initial and, when changed, refined nets, closed-span
quality on the actual tensor grid, world-space verification and unchanged
grade. Retain parent identity, degrees, shapes, all knots, oriented
interfaces, boundary ownership and embedded-edge metadata. No extra
tolerance. A new optimum is irrelevant. Reject intake, changed section,
stale body, proof or storage failure, and broken correspondence without
changing the definition or current body. Never silently search for a
replacement. Angular thresholds and the physical limit remain those of
[P1](section-refinement.md); solver and field reuse are unqualified.

## Scope and evidence

No persistence of the handle, document upgrade, default switch or undo
integration. A native body round trip here keeps the handle alive, not a
restart. See the [restart gate](../blockers/2026-12-23-section-restart.md) and
[open storage decision](../decisions/2026-12-23-section-realization.md).

`cargo test --profile iter --locked --offline --test section_bridges -- replay::`
checks 50 deterministic distinct straight stocks and their oblique, translated
and scaled copies. Retain two axial layers at a height for which a new plan
would use one. Admit the exact limit of 50; refuse the next increment even
when a fresh four-layer construction would succeed. Compare controls by exact
projective products and restore the whole prior result. Also exercise convex
host cuts, a whole-wall bridge, cyclic starts, reopens, native STEP export,
a forged control, false lineage, changed operation and relocated vertex.

After building the offline `section_census` example, run
`python3 scripts/experiments/section_census/axial_replay.py BASE OUT --adapter EXE`
against the [P3 census](section-bridges.md) from this ranking policy. The
exposed jobs are fixed. Apply +1 mm to every height and through depth. For
each previous control `(X,Y,Z,W)` at height `h`, the independent edited
prediction is `(hX,hY,(h+1)Z,hW)` up to a common positive parent gauge.
Check material moments, oriented wall coverage, exact interfaces and knots,
angular and physical ceilings and grade. Retain expected refusals. Omit
`--adapter` to recheck captured data without running a new search.
