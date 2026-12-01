# Edge-treatment multiblock campaign (2026-12-01)

Kind: Capability. Worktree branch: `luna/edge-treatment-t2`; starting
revision: `55201046cf57e18520e4353980fab7f3987e06c8`. The requested source
contract is `CdC_Luna_integration_et_multiblocs_2026-12-01.md` in the user's
existing worktree. That worktree has unrelated uncommitted changes and is
being preserved untouched.

## Owner decisions N1–N11

- **N1:** use isoparametric cuts, reposition the cut net to the offset plane,
  then a collapsed polar tile; the horizontal-slice construction remains a
  test oracle only.
- **N2:** keep `audited_treated_block_complex_v1` and
  `treat_edges_v1`/`selection_space: current` history; replay through the
  public operator and compare.
- **N3:** round irrational contact coordinates once to a dyadic grid with
  per-coordinate error at most `APPROX/4`; certify the positive-weight control
  hull bound and copy shared traces.
- **N4:** fast-forward `main` at green milestones; never force-push.
- **N5:** analysis mode remains refused; no IGA work.
- **N6:** accepted results remain native; refusals preserve the body and are
  visible, with no silent host fallback.
- **N7:** CI remains disabled; commits carry `[skip ci]`, and `.github/` is
  unchanged.
- **N8:** keep new modules below about 800 lines; do not grow
  `spatial_certificate.rs` with new certificate implementations.
- **N9:** integrate the night branch once T2 is complete.
- **N10:** the old SolidCraft case-runner failures are baseline; only new or
  modified cases in this campaign gate the plugin work.
- **N11:** qualify newly admitted classes in SolidCraft 0.52 when its MCP is
  available; otherwise record the unavailable step.

## Baseline and integration

- `origin/main` is `55201046cf57e18520e4353980fab7f3987e06c8`. The previous
  edge-treatment campaign is already present on `main` from `3163bb4` and
  status synchronization `5520104` (T1's source integration is therefore
  already done before this campaign resumed).
- Baseline release failures before T2: `spatial_certificate::tests::higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`
  and `edge_treatment_complex::audited_native_operand_replays_two_independent_treatments`. T2 fixes the former; the latter remains under investigation.
- Existing qualified scope: one-block straight class C and V witnesses,
  native plugin edit/replay for the axis-aligned class-C witness. General
  multiblock treatment is not yet admitted.

## Queue

| Task | Status | Commit | Result / next gate |
|---|---|---|---|
| T2 — exact point-face quotient boundary classification | done | `c856ccb` | Exact homogeneous Jacobian coefficients are divided by the declared point-face factor twice; any zero coefficient plane is classified as indeterminate before interval subdivision. Positive and reversed-orientation cases retain their statuses. |
| T1 — integrate night edge-treatment branch | already integrated | `3163bb4`, `5520104` | Current `origin/main` contains it; after T2, advance `main` with the T2 fix. |
| T3.1–T3.5 — class C chain across multiple blocks | queued | — | Oracle-first construction, shared trace propagation, collapsed tiles, replay, audit and volume. |
| T3.9 — STEP orientation | queued | — | Diagnose repaired faces; signed-volume and opposite edge-use oracle. |
| T3.10 — plugin | queued | — | New multiblock and second-treatment cases; SolidCraft 0.52 qualification if available. |
| T3.6 — second nonadjacent treatment | queued | — | Require replay; adjacent treatment remains a typed junction refusal. |
| T3.8 — arbitrary directions | queued | — | Apply certified dyadic contact path to each span. |
| T3.7 — vertical edges over layers | queued | — | Start with one layer; report split-corner refusals. |
| Background — certificate module split | queued | — | Mechanical refactor only, preserve behavior. |
| Background — legacy two-treatment replay | queued | — | Repair only if it preserves the test's intent; otherwise document blocker. |
| Background — docs and final check | queued | — | Capability matrix, plugin README, final `make check`, coverage report. |

## Log

- 2026-12-01 12:40 CET: Started from `origin/main` at `5520104` in an isolated
  worktree. The user's original worktree contains 156 local changes including
  an untracked copy of the CdC; none were modified. Read the full CdC, current
  `AGENTS.md`, status, campaign report/journal, capability contract and
  architecture guidance. T1 was already integrated; started T2 after indexing
  the clean worktree and locating the point-face certificate path.
- 2026-12-01: T2 exact boundary classifier implemented in the shared exact
  tensor module. Focused `point_face` tests pass (6); complete release library
  suite passes (375). The higher-order case returns the prescribed indeterminate
  reason with zero leaves and zero subdivision depth. The complete release suite
  has only the documented baseline failure in `edge_treatment_complex`; all
  other targets pass. The plugin suite passes (23), and the locked release WASM
  build succeeds (13 existing `dead_code` warnings). The edge-generality ratchet
  and formatting check pass. Next: fast-forward `main`, then start T3.1–T3.5
  from the updated main.

## Next action

Fast-forward the green T2 fix and begin T3.1–T3.5 on a real
multi-block cap-edge chain, using the class-C construction described in the
owner's latest addendum.
