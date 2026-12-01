# Edge-treatment night campaign

## Run and integration state

- Start revision: `4e2d998f3ad1c33eee53898885eb2ee24574f6e0` (`origin/main` at M0).
- Campaign branch: `luna/edge-treatments-night`.
- Evidence revision: `3163bb4`; the campaign was fast-forwarded to `main` at this revision after the owner reiterated that completed work should be available there.
- The fast-forward did not rewrite history. Two baseline tests remain red and are recorded below; all commits retain `[skip ci]` and no workflow files changed.
- Geometry-first construction follows N1. Analysis qualification remains deferred under N5. All campaign commits use `[skip ci]`; no workflow files were changed.

## Qualified construction

| Class | Kernel result | SolidCraft result | Limits |
|---|---|---|---|
| C, open straight cap edge | Fillet and symmetric chamfer accepted for one affine degree-(1,1,1), unit-weight prism block. Pythagorean frames are exact; a non-Pythagorean orthogonal frame uses the certified dyadic contact bound. Candidate is replayed, audited and volume-checked. | SolidCraft 0.52 accepted the axis-aligned witness in one native timeline edit; Undo/Redo and save/reopen were exercised. | Rotated plugin selection is not qualified. Multi-block and curved edges are refused. |
| V, open straight extrusion edge | Fillet and chamfer accepted on the four vertical corners of axis-aligned and rotated single-block square prisms; stored geometry, replay and independent volume checks pass. | No live class-V selection qualification. | One affine source block and one edge per operation. |

The live SolidCraft C-edge witness keeps the body native and adds no host-side
ChamferFeature/FilletFeature. A 1000 mm request was refused atomically in the
desktop. The desktop qualification and values are logged in the campaign
journal.

## Explicitly refused or blocked

- **Two-edge corner and vertex junctions (M7):** a second neighboring cap
  treatment and a direct vertex selection return typed atomic refusals. The
  horizontal-slice mitre remains a test oracle only. See
  [`two-edge-mitre.md`](../../blockers/2026-12-01-two-edge-mitre.md).
- **Closed circular cap rims (M8):** a radius-5 mm through-bore in a 40 by 40
  by 12 mm prism audits and both rims classify as C. The volume oracle matches
  `(40^2 - pi*5^2)*12` within `1e-8 mm^3`. `treat_edges` refuses the closed
  multi-edge chain because the production constructor accepts one open
  straight span. The planar exact NURBS offset passes its circle-span test but
  does not create the 3D band. See
  [`circular-cap-rim.md`](../../blockers/2026-12-01-circular-cap-rim.md).
- **Concave pocket-floor edges (F):** classifier recognizes the edges; the
  treatment path returns `UnsupportedEdgeClass` and preserves the operand.
- **Face selection expanding to several cap edges:** returns
  `JunctionUnsupported { UnsupportedCreaseCount }` atomically.
- **Cross-entity tangent-chain selection:** returns
  `JunctionUnsupported { UnsupportedCornerGeometry }` atomically.
- Analysis mode is refused as `AnalysisModeUnavailable`. Asymmetric
  chamfers, general rational edges, multi-block propagation and arbitrary
  junctions remain unqualified.

## Verification

- Focused kernel group:
  `cargo test --release --test edge_m9_refusals --test edge_request_preflight --test cap_edge_constructor --test edge_treatment_oracle --test mitre_corner` — **24 passed**.
- Exact NURBS circle-offset primitive:
  `cargo test --release --lib rational_circular_nurbs_offset_remains_exact_and_curved` — **1 passed**.
- SolidCraft plugin unit tests:
  `cargo test --manifest-path plugins/solidcraft-trivariate/Cargo.toml` — **23 passed**.
- Release WASM plugin build succeeded:
  `cargo build --locked --release --target wasm32-unknown-unknown --manifest-path plugins/solidcraft-trivariate/Cargo.toml`.
- `cargo fmt --all -- --check`, `git diff --check`, and the edge-generality
  ratchet pass.
- `make check` ran the ratchet successfully, then stopped at
  `spatial_certificate::tests::higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`:
  372 library tests passed, one failed because the certificate reports
  `depth budget exhausted before positivity was proved` instead of the
  assertion's expected higher-order-boundary reason. This same failure was
  reproduced on the untouched `origin/main` baseline; no assertion was
  weakened.
- Full `cargo test --release --no-fail-fast` exits 101. Only two targets
  fail: `--lib` (372 passed, one pre-existing certificate-reason assertion
  failure) and `--test edge_treatment_complex` (9 passed, one pre-existing
  legacy two-treatment replay failure, `selected crease requires a curved rail
  constructor`). The stale `edge_profile_preflight` expectation was corrected
  to the current typed `UnsupportedEdgeClass` result and passes, including in
  this full run. All other release test targets pass.

## Conclusion

The requested basic geometric plugin path works for the qualified single-edge
straight prism case: select, fillet/chamfer, native timeline edit, undo/redo,
save/reopen and re-audit. The operator is not yet generic across the listed
classes. The M7 and M8 blockers and typed F/multi-selection refusals are
reproducible, documented limits. `make check` and the full release run remain
red on the two documented baseline tests; the campaign nevertheless now lives
on `main` at the owner's direction, with those failures kept visible.
