# Collar preparation of wide reentrant fans (resolved, in `main`)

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

## Contract change (closed)

`tests/embedded_edge_templates.rs::an_unrepresented_dividing_ray_is_not_silently_admitted`
required `Err(NoExistingDividingRay)` on an open reentrant fan near a full
turn. The owner integrated the change into `main` (`20ab20a`); the test now
requires an explicit admission: the certificate names the new-ray or
free-collar stage, the area is preserved, two cells meet the corner and the
source is unchanged.

The free collar first ignored the caller's `collar_clearance_fraction`
(external review, 2026-12-04): it always started at `λ = 1/2`. It now tries
`λ = c, c/2, ..`, which is the same sequence for the default `c = 1/2`, and
reports the chosen `fold_scale` in the certificate; a unit test checks the
bound for `c = 1/1000`.

## Free collar fallback (resolves the remaining refusals)

After `cee5cce`, four bodies (gen13, gen14, gen16, gen19) still refused with
`Template(BudgetExceeded)`. They contain a planner cell with an angle near
180° at the reentrant corner and an outer edge close to it. A first version
of this note called that a local impossibility; **that was wrong** (the
argument only covered the ray-based connectivity). The external audit gave
a seven-cell collar for the exact input
([witness](../reviews/2026-12-04-generality-audit/collar_counterexample_math.md)).

`src/embedded_edge_templates/free_collar.rs` now generalizes it, as the
final fallback of `prepare_collar` when the ray-based collar finds no
certified candidate:

1. fold cells are the parallelograms `[E, A, A+Y, Y]` and `[E, Y, Y+B, B]`,
   with `A = λ R0`, `B = λ Rq` on the material-boundary rays and `λ Y` a
   dividing direction (existing feasible ray or new ray in the strict cone);
   `λ = 2^-1 .. 2^-12`, largest first;
2. the transition polygon `[A, R0 .. Rq, B, Y+B, Y, A+Y]` is split into
   strictly convex quads without new points, by dynamic programming over
   internal diagonals (each diagonal avoids the boundary and has its
   midpoint inside);
3. the unchanged template certificate decides; the certificate method names
   the free collar.

Outer edges and outer vertices are never modified. Fans accepted by the
ray-based collar keep their previous output. If both stages fail, the first
typed error of the ray-based stage is returned.

Result: **24 of 24** corpus bodies prepare (20 after `cee5cce`, 15 on
`main`). The unit test `nearly_flat_corner_cell_uses_the_free_collar`
covers the audit input with a fold up to `λ = 1/2` instead of the witness's
`1/100`.

A uniform minimum-angle contract on the planner remains rejected: with two
cells at the corner, a bound `π − δ` per angle is incompatible with
reentrant angles close to `2π`, and an angle bound gives no metric capacity.

## Verification after the free collar (2026-12-04)

Run with a target directory private to the worktree
(`CARGO_TARGET_DIR=<worktree>/target`), see "Build hygiene" below.

| Command | Result | Duration |
|---|---|---|
| `cargo test --release --lib embedded_edge` | 16 passed | 0.4 s (2 min with build) |
| `cargo test --release --test embedded_edge_templates` | 4 passed, 1 failed: the contract test above | 3.1 s |
| `cargo test --release --test embedded_edge_preparation` | 6 passed, 1 failed: the pre-existing `main` failure (`pocket_pocket_footprint_below`) | 152 s |
| `make check-integration` | all steps pass; generality sweep T2 in 41 s | 3 min 2 s |
| `edge_generality_corpus_inventory` | 24/24 bodies prepare | 282 s |

## Build hygiene

Linked worktrees must not share one Cargo target directory with a checkout
of a different revision of this crate. A build of `main` in a temporary
worktree made a later run on this branch reuse a stale library: an
interrupted full sweep reported `NoExistingDividingRay` on gen06, which the
branch no longer produces. Use `CARGO_TARGET_DIR=<worktree>/target` (or
`make ... CARGO_DEV_TARGET_DIR=<worktree>/target`) when revisions differ.

## Verification after `cee5cce` (2026-12-04, superseded)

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
