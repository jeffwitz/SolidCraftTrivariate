# Collar preparation of wide reentrant fans

Date: 2026-12-04. Kind: Capability (general edge-treatment mission, G1
follow-up on `embedded_edge_templates::prepare_collar`).

## Observation

The G1 corpus (`tests/edge_generality_sweep.rs`, 24 seeded planner bodies)
built every body, but preparation refused 9 of 24 with
`Template(NoExistingDividingRay)`. All refusals come from reentrant fans
wider than a half turn at hole or contour corners. A single refusal makes
the whole body unpreparable, so every edge of those bodies is refused.

## Change made (branch `claude/edge-generality-sweep`)

When no existing fan ray divides the fan into two convex folded cells, the
collar now creates a new dividing ray inside the strict feasible cone
(`new_dividing_rays`), ending on the fan's outer boundary. The internal
junction of one adjacent ray moves onto the new inner vertex, so the
residual edge runs from that vertex to the unchanged outer vertex of the
ray (`junction_variants`). No source edge, outer vertex or material
boundary changes. The unchanged template certificate (strict bilinear
determinants, exact oriented boundary, simple degree-one boundary) decides,
and its method string records the new ray. Fans that have an existing
dividing ray follow the previous code path with identical output.

## Contract change needing approval

`tests/embedded_edge_templates.rs::an_unrepresented_dividing_ray_is_not_silently_admitted`
requires `Err(NoExistingDividingRay)` on an open reentrant fan near a full
turn. With this change that fan is admitted with a certified collar, so the
test fails. It has **not** been modified. Options:

1. Approve the change: the test becomes "an unrepresented dividing ray is
   admitted only with a certified new ray, recorded in the certificate".
2. Keep the refusal contract and drop the change.

## Remaining obstruction (stop rule)

Two approaches were tried on the remaining refusals: a pentagon split of the
residual crossed by the new ray, then the moved junction above with a
search over directions and outward factors (`k`, `k'`). Both fail on fans
where one planner cell has an angle close to 180° at the corner and an outer
edge passing close to it (`nearly_flat_corner_cell_refuses`: angle about
174°, edge at 0.16 of the first ray length). With the new vertex Y on that
edge at parameter `u`, the residual containing Y is convex only if the
inner polyline crosses the previous ray beyond parameter `1 - u`, while the
geometry bounds that crossing by about 0.31 for every admissible `u`. No
local template that keeps the outer edges fixed exists for that cell.

Options:

- Planner contract: a minimum angle margin for cells incident to a sharp
  vertex (the planner quality target already deferred in the embedded-edge
  decision).
- A coordinated two-cell template that also splits the neighbour across the
  near edge (a new template class).
- Per-edge preparation: prepare every other edge and record this one as
  unprepared, instead of refusing the whole body.

## Verification after the change (2026-12-04)

| Command | Result | Duration |
|---|---|---|
| `cargo test --release --lib embedded_edge` | 16 passed | 0.5 s |
| `cargo test --release --test embedded_edge_templates` | 4 passed, 1 failed: the contract test above | 3.2 s |
| `cargo test --release --test embedded_edge_preparation` | 6 passed, 1 failed: `all_thirty_named_sources_prepare_without_refusals` | 160 s |
| same test on unchanged `origin/main` `1b1c5f9` | **same failure** (`pocket_pocket_footprint_below` changed by the support-basis preparation) | 8.5 s run |
| `make check-integration` (T2, includes the new generality sweep T2 in 41 s) | all steps pass | 3 min 7 s including compilation |
| `edge_generality_corpus_inventory` | 20/24 bodies prepare (15/24 before); 4 refuse with `Template(BudgetExceeded)`: gen13, gen14, gen16, gen19 | 234 s |

The named-source failure is pre-existing on `main` and unrelated to the
collar: the changed parent is a pocket support degree-elevated by
`embedded_edge_prepare::floor_basis`, whereas the collar only produces
trilinear cells.
