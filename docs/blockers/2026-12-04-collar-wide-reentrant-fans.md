# Collar preparation of wide reentrant fans

Date: 2026-12-04 (revised after the external audit the same day).
Kind: Capability (general edge-treatment mission, G1 follow-up on
`embedded_edge_templates::prepare_collar`).
Resumption entry point: [resumption guide](../plans/2026-12-04-hard-problems-handoff.md).

## Observation

The G1 corpus (`tests/edge_generality_sweep.rs`, 24 seeded planner bodies)
built every body, but preparation refused 9 of 24 with
`Template(NoExistingDividingRay)`. All refusals come from reentrant fans
wider than a half turn at hole or contour corners. A single refusal makes
the whole body unpreparable, so every edge of those bodies is refused.

## Change made (commit `cee5cce`)

When no existing fan ray divides the fan into two convex folded cells, the
collar creates a new dividing ray inside the strict feasible cone
(`new_dividing_rays`), ending on the fan's outer boundary. The internal
junction of **one** adjacent ray moves onto the new inner vertex, so the
residual edge runs from that vertex to the unchanged outer vertex of that
ray (`junction_variants`). No source edge, outer vertex or material boundary
changes. The unchanged template certificate (strict bilinear determinants,
exact oriented boundary, simple degree-one boundary) decides, and its method
string records the new ray. Fans with an existing dividing ray follow the
previous code path with identical output.

Result: 20 of 24 corpus bodies prepare (15 before). This is a preparation
inventory, not a treatment success rate.

## Contract change needing approval

`tests/embedded_edge_templates.rs::an_unrepresented_dividing_ray_is_not_silently_admitted`
requires `Err(NoExistingDividingRay)` on an open reentrant fan near a full
turn. With this change that fan is admitted with a certified collar, so the
test fails. It has **not** been modified. Options:

1. Approve: the test becomes "an unrepresented dividing ray is admitted only
   with a certified new ray, recorded in the certificate method".
2. Keep the refusal contract and revert `cee5cce`.

## Remaining refusals: a limit of the search, not an impossibility

Four bodies (gen13, gen14, gen16, gen19) still refuse with
`Template(BudgetExceeded)`. They contain a planner cell with an angle near
180° at the reentrant corner and an outer edge close to it
(`nearly_flat_corner_cell_refuses`).

The first version of this note claimed that no local template keeping the
outer edges fixed exists for that fan. **That claim was wrong.** The
argument only covered the current connectivity: two residual cells per
source cell, with one junction moved. The external audit gives a seven-cell
collar for the exact input of that test, keeping every outer edge, with all
28 corner determinants strictly positive for `0 < λ < 21/194` and exact
bidirectional coverage
([witness](../reviews/2026-12-04-generality-audit/collar_counterexample_math.md)).
It connects the new vertex Y directly to two outer vertices, so one residual
cell spans a whole source cell's outer chain.

Limits of that witness: λ is small (fold about 1/100 of the first ray), so
the admissible treatment size there will be small; it is a hand-written
instance, not an algorithm; its coordinates must not enter `src`.

A uniform minimum-angle contract on the planner is not a fix: with two cells
at the corner, a bound `π − δ` per angle is incompatible with reentrant
angles close to `2π`, and an angle bound gives no metric capacity.

## Next step

Generalize the collar to free residual connectivity: choose the two folded
cells from geometry first, then quadrangulate the transition region between
their inner polyline and the fixed outer chain, by geometric predicates.
Acceptance: the four refused bodies prepare, the audit witness input is
admitted (by a construction found by the algorithm, not copied), the
existing fans keep identical output, and the template certificate is
unchanged.

## Verification after `cee5cce` (2026-12-04)

| Command | Result | Duration |
|---|---|---|
| `cargo test --release --lib embedded_edge` | 16 passed | 0.5 s |
| `cargo test --release --test embedded_edge_templates` | 4 passed, 1 failed: the contract test above | 3.2 s |
| `cargo test --release --test embedded_edge_preparation` | 6 passed, 1 failed: `all_thirty_named_sources_prepare_without_refusals` | 160 s |
| same test on unchanged `origin/main` `1b1c5f9` | **same failure** (`pocket_pocket_footprint_below` changed by the support-basis preparation) | 8.5 s run |
| `make check-integration` (T2, includes the generality sweep T2 in 41 s) | all steps pass | 3 min 7 s including compilation |
| `edge_generality_corpus_inventory` | 20/24 bodies prepare (15/24 before); 4 refuse with `Template(BudgetExceeded)`: gen13, gen14, gen16, gen19 | 234 s |

The named-source failure is pre-existing on `main` and unrelated to the
collar: the changed parent is a pocket support degree-elevated by
`embedded_edge_prepare::floor_basis` (commit `77e99f9`, after the test was
written in `45673c7`), whereas the collar only produces trilinear cells.
