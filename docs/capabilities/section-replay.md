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

## Development results

On the source of `95a6baaf`, the adapter and independent oracle checked
all 502 old states, +1 mm height edits, old/new body readbacks and exact
restorations. Excluding `plate` and `offset`: 425 A, 75 B, no refusal;
8,604 wall pieces checked. No count is for unseen inputs. A separate six-job
probe also rejected all six substitutions of an operation identity.

[Timing protocol](../plans/2026-12-23-section-edit-profile.md) fixed at
`60e1884e` after local combination with chart reuse. Each forward edit
includes both the old-state replay and the proposed one, without a chart
cache. One warmup excluded, three runs, release, process CPU **ms**. Parsing,
initial search, body readback, restoration and disk I/O are outside the timer.
Check the initial and edited bodies against the previously audited records.

| Input | Minimum | Median | Maximum |
|---|---:|---:|---:|
| `plate` | 27.67 | 27.91 | 27.95 |
| `offset` | 30.71 | 30.74 | 31.73 |
| `skew-22` | 77.13 | 77.47 | 78.50 |
| `margin-29` | 29.34 | 29.99 | 31.00 |
| `cluster-7` | 40.98 | 41.42 | 41.88 |
| `cluster-22` | 64.97 | 65.63 | 65.90 |
| `cluster-37` | 53.80 | 54.76 | 54.76 |
| `grid-2` | 61.27 | 62.24 | 63.45 |
| `row-24` | 44.47 | 44.53 | 44.67 |
| `slit-28` | 31.06 | 31.31 | 32.01 |
| `notch-11` | 49.51 | 49.67 | 49.71 |

Median range 27.91–77.47 ms on these 11 exposed jobs. These are
not competing edit implementations. Do not compare to the search-only
timings as if they were the same operation. No host-latency, solver,
restart, field-reuse or migration claim.

At `60e1884e` with search reuse from `73eb82ea`, the three `replay::`
tests and nine Python census tests passed. A second full run using the
release `section_census P4-height` example gave identical captured JSON
for each of the 502 earlier states, edited bodies and result summaries
relative to the first in-memory run. In both runs the adapter checks exact
restoration before returning. This test keeps the handle alive throughout.
It does not establish reopen-after-restart or prove all possible edits.

### Exchange checks for these edits

Independently feed the 502 resulting native bodies to the separate STEP
exporter `5281264a` (#315). Open Cascade accepts one valid solid with a
single shell in each of the 502 design-edge and 502 conforming exports.
Compare against the original polygon moments at height `h + 1`, not a
measurement of the proposed body: multiply volume by `(h + 1) / h`, keep
the planar centroid and use `(h + 1) / 2` axially. Maximum absolute volume
discrepancy below 2.33e-10 and 3.50e-10 mm³ respectively, each centroid
component below 1.00e-13 mm. These checks cover separate revisions through
the native wire format, not a combined kernel build or a host document.
