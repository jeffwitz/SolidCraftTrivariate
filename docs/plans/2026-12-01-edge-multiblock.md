# Edge-treatment multiblock campaign (2026-12-01)

Kind: Capability. Worktree branch: `luna/edge-multiblock`; current
integration base: `bd061246c827a5108095cb03ed0241945118b912`. The requested source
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

## Baseline at campaign start and integration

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
| T2 — exact point-face quotient boundary classification | done | `c856ccb`, `bd06124` | Exact homogeneous Jacobian coefficients are divided by the declared point-face factor twice; higher-order boundary zeros are classified as indeterminate before interval subdivision. The regression is present on `main`. |
| T1 — integrate night edge-treatment branch | already integrated | `3163bb4`, `5520104` | Present on `main`; current campaign base also includes T2. |
| T3.1–T3.5 — class C chain across multiple blocks | repaired on patch branch | based on `8786848` | Exact central end planes plus complete convex terminal fans; the real perforated-plate fillet and chamfer pass geometry, volume and replay. See the correction report for generated-corpus results and scope. |
| T3.9 — STEP orientation | passed on patch branch | based on `8786848` | Five native/STEP states pass raw and imported opposite-edge-use, closed-solid, coefficient, signed-volume and material-probe checks. |
| T3.10 — plugin | not started | — | No multiblock plugin qualification. The existing single-block plugin case is not evidence for this task. |
| T3.6 — second nonadjacent treatment | passed on patch branch | based on `8786848` | Two operations on the same perforated multiblock body, with support-layer preparation, qualified radial descendants, exact current-selection replay and volume checks. |
| T3.8 — arbitrary directions | partial, general directions unqualified | based on `8786848` | Corpus covers exact monomial rotations, translations and uniform scales. Existing one-block dyadic qualification does not establish arbitrary-direction multiblock coverage. |
| T3.7 — vertical edges over layers | not started | — | No vertical-edge multiblock result. |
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
  and formatting check pass. T2 was committed as `c856ccb` and documented in
  `bd06124`; both are already on `main` at the current base revision.
- 2026-12-01: T3 implementation attempt committed and pushed on
  `luna/edge-multiblock` as `95c9313e8ecee348dc0beda213405278e8c50c88`.
  `request.rs` now forwards all block spans of an open straight design-edge
  chain. The constructor uses a single pair of seed cuts, closes them over the
  conforming block-face graph, transfers source-face lineage through
  `boundary_children`, and creates one polar tile per span. The real fixture is
  a 40 x 40 x 12 mm plate with an exact circular through-bore; the selected
  outer cap edge resolves across multiple partition blocks. A 0.25 mm fillet
  is refused atomically with `CertificateNegative`: strict geometric
  certification finds a nonpositive determinant bound on a generated child.
  Reducing the size and trying a chamfer do not qualify the chain. Omitting the
  contact-row recale instead makes the output shell non-manifold. The safe
  regression therefore checks typed refusal and byte-identical prior state;
  it does not count as T3 acceptance.
- 2026-12-01: a separate two-treatment replay passes on a single-block prism
  (0.25 mm, then 0.05 mm on a nonadjacent edge). This is only a single-block
  baseline, not the required multiblock second treatment. Formatting, all 375
  release library tests, the prescribed targeted suite, and the renamed
  single-block replay test pass. No full CI or `make check` was run.

- 2026-12-01: Resumed from `8786848` for the owner-requested repair. The old
  child has exact determinant `-237679/60000` at a strictly interior point.
  Preserving source end planes alone removed the fold but left incomplete
  terminal material treatment. Added exact convex fan preparation, polar
  terminal wedges, and support-layer transport without a host fallback.
- 2026-12-01: Qualified the contact-edge singularity and exact radial children
  created by subsequent cuts. Qualification is reconstructed from control nets;
  the strict certificate remains separate. The second opposite-edge treatment
  now succeeds on the actual multiblock result, not only the prism baseline.
- 2026-12-01: Generated variants exposed redundant physical entry cuts and a
  global homogeneous-gauge overflow. Entry cuts now reuse the initial exact
  closure; contact targets are planned before mutation and encoded per block.
  The original corpus case 19 at 0.25 mm is outside its exact local bound
  7/96 mm, so it remains a negative regression; positive generated sizes use
  an independent bound while retaining all shapes, placements and the seed.
- 2026-12-01: Independent OCP qualification is complete for source, placed
  source, fillet, chamfer, and two operations. The import-volume threshold is
  1e-6 mm^3 times scale^3, separately documented from the unchanged native
  2e-8 mm^3 times scale^3 check. Raw STEP surface coefficients are also verified.
  Detailed final test and integration-gate results are in
  `docs/cad/edge-multiblock-j1-validation.md`.
- 2026-12-01: The repair is split into reviewed commits `c4c247e` (exact wedge
  proof and shared arithmetic), `37c7a56` (terminal fan preparation), and
  `967f90b` (public integration and independent regressions). The 50-case corpus,
  381 library tests and 32 focused integration tests pass. A separate exact
  storage near-miss is retained with `ArithmeticOverflow`. Formatting and the
  generality ratchet pass. The legacy replay failure is reproduced unchanged
  on a clean `8786848` checkout. No remote branch or workflow was modified.
- 2026-12-01: The global optimized Rust suite completed: 819 passed, two
  preexisting failures and ten ignored. The obsolete closed-profile diagnostic
  assertion also fails on clean `8786848`; `41176fb` aligns it with the existing
  open-chain restriction while preserving typed refusal and atomicity checks.
  Its focused rerun passes, bringing the targeted total to 33. Only the legacy
  curved-rail replay failure remains unresolved. The debug `make check` was
  interrupted during the slow curved-source corpus; the published-geometry
  gate passed independently. CI and SolidCraft desktop qualification were not run.

## Next action

Review and integrate the prepared J1 patch using the validation report. Run
SolidCraft 0.52 desktop qualification when its MCP is available. Multiblock
class V over layers, arbitrary-direction multiblock frames, circular rims and
vertex blends retain their separate qualification tasks and blockers.
