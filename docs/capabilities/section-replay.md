# Locked section replay — P4

**Capability, explicit library operation only.** A successful polygonal or explicitly requested curved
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

## Scope of the in-memory operation (#319)

A native body round trip with the handle alive is not a restart. These
checks precede the [separate prototype](#immutable-revision-prototype).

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

## Immutable revision prototype

**Capability / separate from #319.** [Owner-approved scope](../decisions/2026-12-23-section-realization.md),
not a stable public encoding. Only `NativeFeature::compile_locked_section`
starts a search. The existing immutable revision contains the unchanged
ordered definition, an automatic policy under `section.replay`, and one
native body. `polygonal-section:locked-charts-v1` identifies the policy,
not a new body or recipe family. The reference covers the entire revision.
The policy binds the definition, intrinsic anchor, named wall intervals,
ordered cuts, designated junctions, actual face factorizations (smooth, fan or
ordered corner indices), parent names, directional and axial factors and
grade. Proposal kind is diagnostic; no search ordinal, temporary cell,
editable wall, alternate body, or geometric substitute is saved.

* On explicit creation, replay the encoding and require body equality before
  returning. On `verified_revision`, verify the external reference, check
  the data and rebuild wall pieces from source intervals. Require ordered,
  gap-free coverage and exact incidence: cuts in material, no crossings
  or overlaps, split junctions and a connected graph. Replay the recorded
  charts and grid through L1; never run chart selection or layout search.
  Reapply D8, physical mapping and regularity tests and compare the entire
  canonical record, including the saved body and lineage. Do not construct
  a volume from untrusted saved dimensions. A digest is not a proof.
* Bounds on the parsed recipe and policy, separately: depth 12, at most
  `spline::MAX_CONTROLS` nodes each, lists/maps up to 256, keys up to 128
  bytes, strings up to 256 and numbers up to 64. At most 256 source edges
  and 256 split pieces plus cuts in aggregate. Use canonical stored ratios,
  factors in {1, 2, 4, 8, 16} and at most `spline::MAX_CONTROLS` total
  tensor spans. These are refusal budgets, not geometric tolerances.
* `edit_locked_section` takes the entire revised definition. Keep the
  in-memory edit contract above, including the old-body check. Replace
  state only after the new policy also passes readback. A changed opening,
  treatment, non-through extent, unsupported policy, stale binding, lost
  identity, failed proof or unrepresentable result cannot trigger a new
  plan. An old feature without this policy cannot use this operation.
  No changes to host permissions, dimensional fallback, solver admission
  or the default constructor. An internal cut remains unselectable.

### Proposal compatibility (#319–322 and #325)

The published #322 table omitted #320's `Extension`, unlike the private
combined check below. Keep the existing spellings (`rays`, `chord`, `slide`,
`bridge`, `host`, `extension`); generate both directions from one exhaustive
match per enum. Missing variants and duplicate spellings are compile errors;
unknown input still fails. `section_bridges` exercises each actual winner,
its transformed copy, reopening and exact restoration. A proposal label is
not a geometric witness: always verify the arrangement and body.

If the retained grid cannot certify the physical limit, the in-memory error
identifies the first parent and zero-based tensor span. The feature reports
a retained-grid condition refusal, distinct from a stale body or a changed
section. The independent axial oracle recomputes the offending span from
the edited homogeneous net. No new search, threshold or automatic change
of layer count. The additional curve intake below is explicit.

### Development checks at `1caf85ac`

`cargo test --profile iter --locked --offline --test section_bridges
--test section_patches --test station_recipes`: 16, 49 and 8 active
passed; 31 and 2 pre-existing ignored cases in the last two suites were
not run. The 50-stock generator and its transformed copies also pass
through the revision reader, edit and exact restoration, including refusal
of the first excessive height. Negative tests rehash the altered revision
and body. A child process reopens a two-layer revision, edits height 300
to 160 (a new search would use one layer), and refuses 401. The parent
restores either immutable reference. This is not a host undo test.

`cargo build --profile iter --offline --locked --example section_revision`:
use `create` on one definition, `reopen` on `{text, reference}` and `edit`
with an additional `design`, each invocation in a fresh process. On
`plate`, `offset` and indices 0–4 from each of the ten exposed P3 families,
52/52 old and +1 mm records (45 A, 7 B) matched the audited in-memory
bodies. The independent axial oracle checked 893 wall pieces. Reopen both
states, then restore the original height: all 52 original revision texts
were recovered byte for byte. Not a new draw, cost measurement or T3.
No combined test with later proposal kinds, no curves, independent hole
motion, host document or format freeze.

### Combined restart check on the two external families

`af176603`, isolated staging, not part of the unmodified prototype above:
include [orthogonal wall extensions](section-bridges.md#orthogonal-wall-extensions)
and the [integer origin fallback](section-search.md#exact-origin-fallback-for-oversized-lattices).
The policy also recognizes the diagnostic `extension` label. As before,
replay the recorded arrangement, never the proposal generator. No approved
public encoding or automatic upgrade is implied.

Use the `section_revision` example in fresh processes on the 20 `ellholes`
and 20 `oblique` entries of the [external review](../blockers/2026-12-23-section-review-search.md).
Compare the initial body to the `1bacd965` output before doing any edit.
Require exact reopening of that text, +1 mm height and through depth,
exact reopening of the second text and byte-identical restoration. Compare
both full nets using the same homogeneous prediction as above, including
knots, boundaries and interfaces. Require unchanged policy except for the
definition binding. Recompute the wall coverage and physical certificate.
All 40 passed (26 A, 14 B; 478 and 431 wall pieces respectively by family).
The diagnostic labels were 16 extensions, 12 bridges, 8 convex host layouts,
2 original rays and 2 slides. This supplements the 52 checks on `1caf85ac`;
they are not 92 runs of the same executable. No hole relocation, curved
intake, host integration, held-out coverage or T3 qualification.

## Curved source intervals

The explicit [bridge planner](section-bridges.md#curved-outlines-and-through-openings)
extends library replay to rational sections within its admission guards.
Keep the original immutable definition. Save each exact normalized
interval relative to the **oriented** authored span, including splits
where an automatic ray ends on a curved wall. The order and identity
select the span even for repeated entity names. Require consecutive,
nonempty intervals covering the entire unit domain. Reconstruct the
homogeneous controls by rational Bézier restriction and map the limits
back to the signed source interval. Compare against the actual fragment
on write. Gaps, overlaps, reordered owners and chord substitutions
cannot represent the same saved realization. Polygon sides retain their
linear interpolation. No inference of curve parameters from a chord.

Preflight charges source controls to the existing edge budget. Check the
arrangement, chart kind (including the explicit smooth factorization),
common frame, body and retained grid again on load and on height edits.
No candidate search on reload. Old polygon policies retain their existing
interpretation. A build predating curved support may reject a curved
revision. No new recipe, second body, default reader or desktop permission.
The curved policy extension is for explicit review before release.

The restart regression sends a revision to a fresh test executable. The
child reopens it, changes height, restores the exact original bytes and
rejects a falsified partial arc. Run the existing `section_bridges`
persistence tests alongside `section_arcs`.
