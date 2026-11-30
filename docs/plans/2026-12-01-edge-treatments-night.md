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
| M0 — branch, baseline, journal and contract reconciliation | done | — | Base `4e2d998f3ad1c33eee53898885eb2ee24574f6e0`; isolated worktree `/tmp/sct-edge-treatments-night`; current `origin/main` clean. Baseline has one library failure and the already-known history-replay failure; full rustfmt check is also red on untouched files. |
| M1 — exact straight class-C cap-edge witness and independent volume oracle | todo | — | Polygonal section, Pythagorean wall direction; convex/concave classification and typed near-miss. |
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
- Baseline: `cargo fmt --all -- --check` fails on pre-existing formatting in `src/edge_cap_chain.rs`, `src/edge_treatment_complex.rs`, `src/interchange.rs`, `src/lib.rs` and `tests/edge_profile_preflight.rs`; no baseline formatting changes were applied.
- Baseline: `cargo test --release --lib` has 369 passed and one failure: `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`, because the certificate reports `depth budget exhausted before positivity was proved` instead of the expected higher-order-boundary reason. This failure is outside the edge-treatment path and remains visible.
- Baseline: `cargo test --release --test mitre_corner` passes 2; `collapsed_tile_smoke` passes 1; `edge_request_preflight` passes 8; `edge_profile_preflight` passes 1. `edge_treatment_complex` has 9 passed and its documented baseline failure `audited_native_operand_replays_two_independent_treatments` (error: `selected crease requires a curved rail constructor`).
- Baseline rustfmt is not clean. No formatting-only edits to unrelated files were made in M0; the failing files are listed above.

## Next action

Commit and push this journal as M0, then start M1 by tracing the current request, propagation and collapsed-tile APIs and writing the exact straight-cap independent oracle before production construction.
