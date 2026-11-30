# Edge treatments night run (2026-12-01)

Capability: generic native trivariate chamfers and fillets through SolidCraft.

## Owner decisions for this run

### N1 — Construction path

Use isoparametric cuts, reposition the cut net onto the offset plane, then use a collapsed polar tile on the fillet axis. The horizontal-slice construction in `tests/mitre_corner.rs` is not used in production: it imposes a rational parameterization in z on neighboring blocks and therefore creates nonconforming traces. It remains a test oracle.

### N2 — Accepted model format

Use the existing schema `audited_treated_block_complex_v1`, with history `solidcraft_operand` (`audited_native_operand_v1`). Add an operation record `"engine": "treat_edges_v1"` with `"selection_space": "current"`, the selection, operation, rational sizes and approximation tolerance. Replay calls `treat_edges` on the current model and compares. Write `docs/decisions/2026-12-01-treat-edges-operand-history.md` with the statement “Approved by the owner on 2026-12-01 (pre-authorized in the night specification)”.

### N3 — Certified rounding (D8)

When a required unit normal is irrational, round each computed contact point once to a dyadic rational `2^-k`. Choose the smallest k for which the error per coordinate is at most `APPROX/4`, or 0.25 µm. The deviation bound is the maximum control-point displacement, by the convex-hull property of a positive-weight rational Bézier curve; it must remain at most `APPROX` (1 µm). Shared traces are copied, never recomputed. Report `ConstructionAccuracy::CertifiedApproximation`, its bound and method.

### N4 — Integration

Advance `main` by fast-forward at every green milestone. This is an exception to prior review-before-integration rules; Astra will review in the morning. Never force-push `main`.

### N5 — Analysis

D4 applies: analysis is deferred. Requests with `RegularityMode::Analysis` are refused with `AnalysisModeUnavailable`. No field-space work or singular quadrature.

### N6 — Host

An accepted result remains a body with status `native`. A refusal leaves the body unchanged and is displayed; never silently fall back to a host operation.

### N7 — CI

CI stays disabled: every commit ends with `[skip ci]`, and no `.github/` file is modified.

### N8 — Size

PR size is unrestricted for this single branch. Keep each new module below about 800 lines. Do not grow `src/spatial_certificate.rs` (1,847 lines); put new certificates in a new module.

## Queue

The supplied night specification names M0–M9 but does not include a separate milestone table. This queue maps those IDs to the stated minimum and its ordered extensions; it does not expand the admitted geometry beyond the decisions above.

| Milestone | Status | Commits | Notes |
|---|---|---|---|
| M0 — branch, baseline, journal and contract reconciliation | done (not integrated) | `M0 journal`; `M0 baseline-format` | Base `4e2d998f3ad1c33eee53898885eb2ee24574f6e0`; isolated worktree `/tmp/sct-edge-treatments-night`; current `origin/main` clean. Rustfmt now passes. Baseline integration is not green: two native test failures and 23 failures in the 0.52 plugin case runner; keep `main` unchanged until a milestone gate is green. |
| M1 — exact straight class-C cap-edge witness and independent volume oracle | in progress | — | Polygonal section, Pythagorean wall direction; convex/concave classification and typed near-miss. Oracle is being written before production construction. |
| M2 — generic kernel constructor, audited complex, and `treat_edges` history/replay | todo | — | N1/N2; geometry-first validity, collapsed singularities recorded; analysis refused. |
| M3 — SolidCraft ribbon selection and one atomic native timeline edit | todo | — | No host construction or silent fallback. |
| M4 — native operand persistence, reload/re-audit, undo/redo and refusal atomicity | todo | — | N2/N6; retain native status. |
| M5 — non-Pythagorean wall direction using the certified dyadic rounding policy | todo | — | N3; maximum total deviation ≤ `APPROX`. |
| M6 — extrusion-parallel (V) edges | todo | — | Existing support and lineage only; typed refusal outside proved domain. |
| M7 — two-edge mitres / corner junctions | todo | — | Reuse collapsed-corner construction; do not use the test slice builder in production. |
| M8 — circular cap rims and other closed edge chains | todo | — | Reuse rational NURBS operations where the physical validity proof applies. |
| M9 — concave edges, multiple/tangent selections, final docs and integration checks | todo | — | Continue after any blocked predecessor; report every unqualified class honestly. |

## Known failing tests

- `audited_native_operand_replays_two_independent_treatments` (known red since `623fe0e`; repair it if M2 modifies its replay path).
- `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid` (reproduced on the untouched `origin/main` baseline; the certificate is indeterminate but its reason differs from the test's expected reason).

## Log

- 2026-11-30 23:52 CET: M0 started. Read the user night specification, `AGENTS.md`, `docs/STATUS.md`, active edge-treatment and design-B-rep contracts. Fetched `origin`; created `luna/edge-treatments-night` from clean `origin/main` at `4e2d998f3ad1c33eee53898885eb2ee24574f6e0`. Indexed this worktree with codebase-memory MCP. Found `treat_edges` still returns `SectionPlannerRefused` after successful preflight; collapsed-corner kernel witnesses are present but not wired to the operator. Existing worktree at `/home/jeff/Code/SolidCraftTrivariate` has unrelated uncommitted changes and is left untouched.
- 2026-12-01 00:25 CET: M0 complete and pushed to `origin/luna/edge-treatments-night` at `f7ed832`; not merged to `main` because baseline milestone checks are red. Started M1 after rereading the journal. `docs/STATUS.md`, `docs/architecture.md`, `docs/cad/edge-treatments-plan.md` and the approved 2026-11-30 D4 decision already permit geometry-first construction with boundary-parametric singularities, provided physical validity, coverage, conformity and provenance are proved. The night spec prohibits editing `AGENTS.md`; no AGENTS change is needed for this worktree because its current section 5 already reflects the same D4.
- 2026-12-01 00:30 CET: Wrote the independent single-cap edge reference and first tests before production construction. The oracle uses a length-10 edge in a rational 3-4-5 orientation, radius/setback 2 mm, with convex removal and concave addition formulas `L*r^2*(1-pi/4)` and `L*d^2/2`. The generated rotated prism resolves one semantic class-C edge; a wrong piece index is a typed `HostIdentificationFailed` and preserves the exact operand. `cargo test --release --test edge_treatment_oracle` passes (2 tests), `cargo fmt --all -- --check` passes, and `git diff --check` passes. The lib suite reproduces the one known baseline failure (369 passed; `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`). No volume constructor has been implemented yet.
- Baseline: `cargo fmt --all -- --check` initially failed on pre-existing formatting in `src/edge_cap_chain.rs`, `src/edge_treatment_complex.rs`, `src/interchange.rs`, `src/lib.rs` and `tests/edge_profile_preflight.rs`. `cargo fmt --all` changed only those five files (25 insertions, 10 deletions); the check now passes.
- Baseline: `cargo test --release --lib` has 369 passed and one failure: `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`, because the certificate reports `depth budget exhausted before positivity was proved` instead of the expected higher-order-boundary reason. This failure is outside the edge-treatment path and remains visible.
- Baseline: `cargo test --release --test mitre_corner` passes 2; `collapsed_tile_smoke` passes 1; `edge_request_preflight` passes 8; `edge_profile_preflight` passes 1. `edge_treatment_complex` has 9 passed and its documented baseline failure `audited_native_operand_replays_two_independent_treatments` (error: `selected crease requires a curved rail constructor`).
- Full baseline: `cargo test --release --no-fail-fast` exits 101 with only the two failures listed above; all other test targets pass. Post-format `cargo test --release --lib` reproduces the one library failure (369 passed, 1 failed).
- Plugin baseline: `cargo test --manifest-path plugins/solidcraft-trivariate/Cargo.toml` passes 23 tests. The locked release WASM build for `wasm32-unknown-unknown` succeeds (40 crates, 0 errors, 13 pre-existing `dead_code` warnings from `src/host_design_edges.rs`).
- Workflow tools: downloaded to `/tmp` without system installation; `wasm-tools` 1.262.0 SHA-256 matches `655b8df67d54c3ef9b52fc237c4e94bbfbb5f5f43825245cb0940a7002a9ed65`, and SolidCraft 0.48.1 `.deb` matches `4f2991b4c0c02e9a58843917ff7b0277c9668d051cb3da272ea363be5e5c0257`. Extracted CLI reports 0.48.1. The wrapped component and WIT inspect succeed. SolidCraft 0.48.1 `plugin check` rejects the current `plugin.preview` manifest field. The installed 0.52.0 `plugin check` passes with one pre-existing warning (`icons/compute.svg` uses unsupported SVG path command `V`).
- The 0.52.0 `plugin test --require-cases --json` baseline reports 39 passed and 23 failed. Failures include native ribbon selections lacking lineage, multi-selection currently rejected, and older extrusion fixture expectations; the detailed JSON remains in `/tmp/sct-edge-night-tools/` only. These are baseline observations, not regressions from this branch.

## Next action

Implement the first complete single class-C edge treatment on a straight rational prism: cut/reparameterize the affected corner spans, construct exact chamfer/fillet tiles, audit shell/coverage and compare volume against the independent reference before extending to generic partitioned bodies.
