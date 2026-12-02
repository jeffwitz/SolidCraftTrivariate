# Edge treatments night run (2026-12-01)

Historical campaign record. Its Bezier-cell construction and single-block
operators are not the current architecture for new native edits. The approved
parent-preserving straight extrusion-edge capability was integrated into
`main` from `codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02.
Use the current capability matrix in `docs/STATUS.md`; curved edges, cap-edge
terminations, junctions and SolidCraft persistence remain separate gates.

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

**Integration clarification after the final report:** the owner reiterated
that completed campaign work must be available on `main`. The coordinator
fast-forwarded `origin/main` from `4e2d998` to `3163bb4` without rewriting
history, despite the two documented baseline failures. All campaign commits
remain marked `[skip ci]`.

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
| M1 — exact straight class-C cap-edge witness and independent volume oracle | done (branch only; API wiring follows in M2) | `8a56f08`, `cad2c38` | One affine Pythagorean prism cell now replaces its cut corner with the exact swept rational fillet/chamfer tile; independent cap-volume integration and complex audit pass. |
| M2 — generic kernel constructor, audited complex, and `treat_edges` history/replay | implemented on branch; `make check` blocked by one documented baseline failure | `Capability: route cap-edge request through audited local constructor` | N1/N2; one class-C single-span cap-edge witness now runs through `treat_edges`, preserves lineage, records and replays `treat_edges_v1`, performs geometric re-audit, and refuses analysis mode. Run `make check` before any main fast-forward. |
| M3 — SolidCraft ribbon selection and one atomic native timeline edit | done (branch only) | `Capability: record M3-M4 native SolidCraft qualification` | On SolidCraft 0.52.0, `plugin.run` accepted a single top cap-edge fillet and chamfer through the trivariate kernel, replaced import feature 2 in one undo step, kept one closed body and matched independent volume oracles. No host `ChamferFeature` was added. |
| M4 — native operand persistence, reload/re-audit, undo/redo and refusal atomicity | done (branch only) | `Capability: record M3-M4 native SolidCraft qualification` | Saved and reopened the native chamfer with the sidecar unavailable; STEP marker restored one closed native body at 3839.5 mm³ and a subsequent request reached the kernel and returned typed `UnsupportedEdgeClass`. Native undo/redo restores 3840 ↔ 3839.5 mm³. A refused 1000 mm request preserved body volume, timeline, and history. |
| M5 — non-Pythagorean wall direction using the certified dyadic rounding policy | done (branch only) | `8847d31` | N3; orthogonal non-Pythagorean frame is accepted through `treat_edges`, replayed and re-audited. Stored-geometry volume is independently integrated; deviation bound is `APPROX`. Plugin desktop replay of the rotated case is still open. |
| M6 — extrusion-parallel (V) edges | done (branch only) | `Capability: add local extrusion-edge fillet and chamfer` | A single affine block accepts class-V fillets and chamfers on all four vertical corners of an axis-aligned and a rotated square prism (16 request/operation cases). Exact frames remain exact; diagonal frames use the bounded dyadic path. Re-audit and independent volume comparisons pass. Live SolidCraft selection for class V remains unqualified. |
| M7 — two-edge mitres / corner junctions | blocked | `Capability: record two-edge mitre blocker` | Vertex selection is an atomic `JunctionUnsupported`; a second adjacent edge after one accepted edit is an atomic `UnsupportedEdgeClass` because the edited operand is multi-block. The existing collapsed profile corner is not a 3D mitre constructor. See `docs/blockers/2026-12-01-two-edge-mitre.md`. |
| M8 — circular cap rims and other closed edge chains | blocked | `ae3e7b0` | Both circular bore rims classify as C and the source volume matches the analytic oracle. The exact rational-circle offset primitive passes, but the solid operator refuses a closed multi-edge chain because it only constructs one open straight span. See `docs/blockers/2026-12-01-circular-cap-rim.md`. |
| M9 — concave edges, multiple/tangent selections, final docs and integration checks | done; campaign fast-forwarded to `main` at `3163bb4` | `972cb13`, `2bbfccf`, `3163bb4` | Three atomic typed-refusal tests cover concave pocket-floor edges, multi-edge face selection, and tangent-chain expansion. Full release suite exits 101 only on the documented baseline library certificate assertion (372 passed, 1 failed) and legacy `edge_treatment_complex` replay (9 passed, 1 failed); all other targets pass. The stale profile-preflight expectation was corrected to `UnsupportedEdgeClass`. Plugin unit tests (23) and locked release WASM build pass. Final report: `docs/results/edge-treatment-night/README.md`. |

## Known failing tests

- `audited_native_operand_replays_two_independent_treatments` (known red since `623fe0e`; repair it if M2 modifies its replay path).
- `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid` (reproduced on the untouched `origin/main` baseline; the certificate is indeterminate but its reason differs from the test's expected reason).

## Log

- 2026-12-01 08:22 CET: Started M8 after rereading the journal. Build a circular-rim request from an existing rational circular bore model, establish an independent volume oracle, and exercise the public constructor. If the resolver's closed/multi-span representation or the physical offset proof is insufficient, capture the typed refusal and continue to M9.
- 2026-12-01 11:16 CET: M8 is blocked on the missing 3D closed-chain treatment constructor. Added `circular_bore_rims_have_an_independent_volume_oracle_and_typed_closed_chain_refusal`: the bore body audits, integrated stored-block volume matches `(40^2 - pi*5^2)*12` within `1e-8 mm^3`, both circular rims resolve as class C with multiple partition edges, and a selected rim returns atomic `UnsupportedEdgeClass`. The existing exact NURBS circle-offset unit test passes but only proves the planar offset primitive. Recorded the blocker and updated capability/status docs. Reread this journal and started M9: add explicit atomic refusal coverage for class F, multi-edge face selection and tangent-chain selection, then run the final local checks. `main` remains unchanged.
- 2026-12-01 11:18 CET: Committed M8 as `ae3e7b0` and pushed to `origin/luna/edge-treatments-night`. Before M9, reread this journal; add the three refusal tests in a separate integration-test file and verify atomicity, then run the final campaign controls. Do not fast-forward `main` unless the complete milestone gate turns green.
- 2026-12-01 11:25 CET: M9 refusal tests are in `tests/edge_m9_refusals.rs`; all three pass and compare the returned model byte-for-byte with the input. The combined focused kernel group passes 24 tests across M1/M2/M7/M8/M9 and mitre oracles. `cargo test --manifest-path plugins/solidcraft-trivariate/Cargo.toml` passes 23 tests, and `cargo build --locked --release --target wasm32-unknown-unknown --manifest-path plugins/solidcraft-trivariate/Cargo.toml` succeeds. Update the capability/status notes, then run the full final repository checks and write the results report. `main` remains unchanged.
- 2026-12-01 11:36 CET: The first full `cargo test --release --no-fail-fast` run reported three failures: the known baseline library certificate reason, the known legacy two-treatment replay, and the rational-profile preflight's old expectation of `SectionPlannerRefused`. The last expectation became obsolete when `treat_edges` began returning `UnsupportedEdgeClass` for a closed curved rim; updated the test to assert the specific typed refusal and its reason. `cargo test --release --test edge_profile_preflight` now passes. Rerun the full release suite; expect only the two already documented baseline failures and report exact results.
- 2026-12-01 08:15 CET: M7 attempt completed after two general routes were exercised. An explicit design-vertex request returns `JunctionUnsupported` with the original model unchanged. On the rectangle fixture, treating the top edge between sketch entities `a` and `b` succeeds; resolving the adjacent top edge and applying a second request returns `UnsupportedEdgeClass` with the once-treated model unchanged because the constructor only accepts one source block. `cargo test --release --test mitre_corner` passes its two slice-based geometric oracles, but N1 expressly forbids promoting that z-sliced parameterization to production; `prepare_convex_corner` prepares a collapsed section corner, not the 3D shared miter face between two cap-edge tiles. No N1-conforming common tile/trace construction was found, so M7 is blocked with the exact missing construction and options documented. Continue with M8; `main` remains unchanged.
- 2026-12-01 08:15 CET: Started M7 after rereading the journal. Inspect the native multiple-selection request path and collapsed-corner primitives, then attempt the required parametric two-edge mitre without using the horizontal-slice test construction. If it cannot preserve exact traces and pass the geometric audit, record the obstruction and continue to M8.
- 2026-12-01 08:11 CET: M6 completed on the branch after rereading the journal. Generalized the same local cut-and-polar-tile constructor to class-V extrusion edges on one affine unit-weight prism block; it uses the two incident lateral faces as the transverse frame and keeps exact/shared traces. The independent request test covers all four vertical corners on an axis-aligned rectangular prism and on the rotated square prism, each with a fillet and chamfer (16 accepted cases), verifies the analytic volume deviation under the dyadic coordinate bound, integrates stored blocks independently against the reported volume, and replays/audits every result. Focused integration tests pass: 2 cap constructor + 12 request/replay + 2 volume oracle. `cargo fmt --all -- --check`, `git diff --check`, and the edge-generality ratchet pass. `cargo test --release --lib`: 372 pass; only the known baseline certificate-reason assertion fails. Updated the capability contract and status. Commit/push M6 on the campaign branch; no `main` fast-forward because the complete baseline gate remains red.
- 2026-12-01 07:55 CET: M5 committed as `8847d31` and pushed to `origin/luna/edge-treatments-night`. Started M6 after rereading the journal. First add an independent vertical-edge volume/replay test on a one-block rectangular prism, then generalize the local affine polar-tile frame to the two lateral faces meeting along an extrusion-parallel edge.
- 2026-11-30 23:52 CET: M0 started. Read the user night specification, `AGENTS.md`, `docs/STATUS.md`, active edge-treatment and design-B-rep contracts. Fetched `origin`; created `luna/edge-treatments-night` from clean `origin/main` at `4e2d998f3ad1c33eee53898885eb2ee24574f6e0`. Indexed this worktree with codebase-memory MCP. Found `treat_edges` still returns `SectionPlannerRefused` after successful preflight; collapsed-corner kernel witnesses are present but not wired to the operator. Existing worktree at `/home/jeff/Code/SolidCraftTrivariate` has unrelated uncommitted changes and is left untouched.
- 2026-12-01 00:25 CET: M0 complete and pushed to `origin/luna/edge-treatments-night` at `f7ed832`; not merged to `main` because baseline milestone checks are red. Started M1 after rereading the journal. `docs/STATUS.md`, `docs/architecture.md`, `docs/cad/edge-treatments-plan.md` and the approved 2026-11-30 D4 decision already permit geometry-first construction with boundary-parametric singularities, provided physical validity, coverage, conformity and provenance are proved. The night spec prohibits editing `AGENTS.md`; no AGENTS change is needed for this worktree because its current section 5 already reflects the same D4.
- 2026-12-01 00:30 CET: Wrote the independent single-cap edge reference and first tests before production construction. The oracle uses a length-10 edge in a rational 3-4-5 orientation, radius/setback 2 mm, with convex removal and concave addition formulas `L*r^2*(1-pi/4)` and `L*d^2/2`. The generated rotated prism resolves one semantic class-C edge; a wrong piece index is a typed `HostIdentificationFailed` and preserves the exact operand. `cargo test --release --test edge_treatment_oracle` passes (2 tests), `cargo fmt --all -- --check` passes, and `git diff --check` passes. The lib suite reproduces the one known baseline failure (369 passed; `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`). No volume constructor has been implemented yet.
- Commit `8a56f082958ce9a2563c350534b1c258e54879f7` (`Capability: add independent cap-edge treatment oracle [skip ci]`) is pushed to the campaign branch. No milestone integration was attempted; M1 is incomplete.
- Commit `cad2c38` (`Capability: build audited affine cap-edge treatment tile [skip ci]`) is pushed to the campaign branch. The new witness accepts the exact degree-(1,1,1) orthogonal 3-4-5 prism cell, inserts two exact cuts, replaces the selected corner child by one rational polar tile, and retains source-face ownership plus an exact source-to-output side map. Independent 32-point Gauss integration of the stored NURBS volumes agrees with the analytic convex fillet and chamfer removals within `2e-8 mm^3`; `audit_complex` verifies one closed boundary component and exact incidence. The over-limit chamfer is refused as `SizeExceedsLocalLimit`. `cargo fmt --all -- --check`, `cargo test --release --test cap_edge_constructor --test edge_treatment_oracle` (3 passed) and the edge-generality ratchet pass. `cargo test --release --lib` still has only the documented baseline failure (369 passed, 1 failed). M1 remains branch-only until the full M2 milestone gate is green.
- 2026-12-01 01:01 CET: M1 constructor witness complete and pushed at `cad2c38`; it is not integrated into `main` and is not yet exposed by `treat_edges`. Started M2 after rereading the journal; next inspect the frozen request/report API and implement candidate-model assembly plus `treat_edges_v1` replay.
- 2026-12-01 01:37 CET: M2 implementation is complete on the campaign branch. The public request path now accepts one exact straight class-C edge on one affine unit-weight degree-(1,1,1) prism block, applies a symmetric fillet/chamfer polar tile, copies source face lineage and adds a treatment face. The same constructor handles `treat_edges_v1` replay; the accepted geometry is compared exactly after replay. Analysis mode, multi-chain face selection, over-limit sizes and unsupported spans return typed atomic refusals. `edge_request_preflight` passes 10 tests; `cap_edge_constructor` passes 1; `edge_treatment_oracle` passes 2; rustfmt, `git diff --check` and the edge-generality ratchet pass. The library suite is 369/370 with only the documented baseline certificate assertion. `edge_treatment_complex` still has its documented legacy two-treatment failure (`selected crease requires a curved rail constructor`); the new `treat_edges_v1` one-edit history path has a separate passing replay test. The M2 `make check` gate is next; `main` remains unchanged.
- 2026-12-01 02:10 CET: Ran the required M2 `make check` gate. Formatting and both edge-generality checks pass. The full command stops at the library test group: 369 pass, one documented baseline assertion fails in `spatial_certificate::tests::higher_order_point_collapse_is_unresolved_not_rejected_as_invalid` (depth-budget reason differs from expected unresolved-boundary reason). The baseline failure was reproduced on untouched `origin/main`; therefore this milestone is not green and `main` was not advanced. Continue with M3 on the branch.
- 2026-12-01 07:18 CET: M3/M4 SolidCraft 0.52.0 qualification completed on headless MCP sessions. Built a 20×16×12 mm native prism from a one-block `sketch_layers_v2` recipe. `plugin.run` fillet r=2 mm reduced volume from 3840 to 3826.2654824574365 mm³, exactly matching `3840−16·4·(1−π/4)` within host measurement precision. `plugin.run` chamfer d=0.25 mm reduced volume to 3839.5 mm³, exactly matching `3840−16·d²/2`; timeline still contains only the native import (no host chamfer feature). Both operations reported `kernel: trivariate` and `operand_history: true`. Undo/redo restored 3840 ↔ 3826.2654824574365 and 3840 ↔ 3839.5. A 1000 mm fillet request returned typed `UnsupportedEdgeClass`; volume, timeline, and undo/redo history were unchanged. Saved/reopened the chamfer with its native sidecar moved aside: the STEP marker restored one closed body at 3839.5 mm³; a subsequent request reached the native kernel and refused multi-block propagation with the same typed code. Host import reports seven repaired face orientations but does not change volume or closedness; this warning remains visible in the result. A second operation on the untouched opposite edge is still refused because its resolved treatment spans multiple source blocks; this is a measured M5/M6 limitation, not an accepted case. The general SolidCraft plugin test suite is not green (baseline 39 pass / 23 fail on 0.52.0), and M2's make-check baseline failure remains, so `main` was not advanced. Started M5 after rereading the journal.
- 2026-12-01 07:18 CET: Started M5 after rereading this journal. Added exact interval-based frame metrics and the minimal dyadic contact-parameter path for orthogonal non-Pythagorean prism directions. The first volume assertion compared the reported change to the ideal circular section and incorrectly treated the allowed dyadic geometric deviation as report error; replaced it with an independent 32-point Gauss integration of the source and stored candidate blocks. The separate constructor oracle continues to check the ideal removal against the certified scale/length interval. `cargo test --release --test edge_request_preflight --test cap_edge_constructor --test edge_treatment_oracle` passes (15 tests); the API path accepts, replays and re-audits both the fillet and chamfer frame. `cargo fmt --all -- --check`, `git diff --check` and `scripts/check_edge_generality.py --base-ref 4e2d998f3ad1c33eee53898885eb2ee24574f6e0` pass. `cargo test --release --lib` has 372 passed and only the documented baseline failure `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`. Updated the capability contract and status to distinguish kernel/replay qualification from the still-unrun rotated SolidCraft desktop case. Committing and pushing M5 on the campaign branch; `main` remains unchanged.
- Baseline: `cargo fmt --all -- --check` initially failed on pre-existing formatting in `src/edge_cap_chain.rs`, `src/edge_treatment_complex.rs`, `src/interchange.rs`, `src/lib.rs` and `tests/edge_profile_preflight.rs`. `cargo fmt --all` changed only those five files (25 insertions, 10 deletions); the check now passes.
- Baseline: `cargo test --release --lib` has 369 passed and one failure: `higher_order_point_collapse_is_unresolved_not_rejected_as_invalid`, because the certificate reports `depth budget exhausted before positivity was proved` instead of the expected higher-order-boundary reason. This failure is outside the edge-treatment path and remains visible.
- Baseline: `cargo test --release --test mitre_corner` passes 2; `collapsed_tile_smoke` passes 1; `edge_request_preflight` passes 8; `edge_profile_preflight` passes 1. `edge_treatment_complex` has 9 passed and its documented baseline failure `audited_native_operand_replays_two_independent_treatments` (error: `selected crease requires a curved rail constructor`).
- Full baseline: `cargo test --release --no-fail-fast` exits 101 with only the two failures listed above; all other test targets pass. Post-format `cargo test --release --lib` reproduces the one library failure (369 passed, 1 failed).
- Plugin baseline: `cargo test --manifest-path plugins/solidcraft-trivariate/Cargo.toml` passes 23 tests. The locked release WASM build for `wasm32-unknown-unknown` succeeds (40 crates, 0 errors, 13 pre-existing `dead_code` warnings from `src/host_design_edges.rs`).
- Workflow tools: downloaded to `/tmp` without system installation; `wasm-tools` 1.262.0 SHA-256 matches `655b8df67d54c3ef9b52fc237c4e94bbfbb5f5f43825245cb0940a7002a9ed65`, and SolidCraft 0.48.1 `.deb` matches `4f2991b4c0c02e9a58843917ff7b0277c9668d051cb3da272ea363be5e5c0257`. Extracted CLI reports 0.48.1. The wrapped component and WIT inspect succeed. SolidCraft 0.48.1 `plugin check` rejects the current `plugin.preview` manifest field. The installed 0.52.0 `plugin check` passes with one pre-existing warning (`icons/compute.svg` uses unsupported SVG path command `V`).
- The 0.52.0 `plugin test --require-cases --json` baseline reports 39 passed and 23 failed. Failures include native ribbon selections lacking lineage, multi-selection currently rejected, and older extrusion fixture expectations; the detailed JSON remains in `/tmp/sct-edge-night-tools/` only. These are baseline observations, not regressions from this branch.

- 2026-12-01 11:45 CET: The second full `cargo test --release --no-fail-fast` run exits 101 with exactly two failing targets: `--lib` (372 passed, 1 failed at the already reproduced higher-order point-collapse certificate-reason assertion) and `--test edge_treatment_complex` (9 passed, 1 failed at the already documented legacy two-treatment replay). Every other target passes, including the corrected `edge_profile_preflight`, M9 tests, and curved geometry tests. Reran the two failing targets individually and captured their exact failures. `make check` has the same baseline library assertion. Final report is complete; M7 and M8 remain explicitly blocked. No fast-forward to `main` because the night specification requires a green full gate.
- 2026-12-01 11:47 CET: The owner clarified that completed work should be on `main`. `origin/main` had not advanced beyond the campaign base, so `git push origin HEAD:main` fast-forwarded it from `4e2d998` to `3163bb4`; no force push or CI workflow change. Updated status and report to keep the two known failing tests visible while making the integration state explicit.

## Next action

No additional construction task remains in this night queue. `main` now contains the pushed campaign at `3163bb4`; the morning reviewer can resume from the report and journal, with the two baseline test failures and the M7/M8 blockers documented.

## L6a continuation on `luna/native-pocket-termination` (2026-12-02)

This separate continuation starts from `origin/main` at
`c95d74d14050c5906b950b5f3009fde872c738b8`; it does not modify `main`. Q12
is approved only for a straight orthogonal concave edge ending at a planar
floor. The public native treatment and SolidCraft plugin remain out of scope
until the test-only construction is reviewed.

The focused rectangular blind-pocket test now contains a trace-transfer
candidate built from the same prepared operand as the atomic refusal baseline.
It copies the exact candidate fold boundary through the support and partial
support/floor interfaces, preserves the persistent parent ID set/count, and
checks exact structure and interface coorientation. Its lower-complex audit is
limited to this polygonal pocket without holes: Bezier cell incidence, edge
cycle/interval links, vertex disk/sphere links, one orientable connected
boundary shell with Euler characteristic 2, and volume-complex Euler
characteristic 1. Source and candidate interior orientation are positive;
non-cap lower boundary faces compare exactly and the complete cap has the same
simple oriented boundary chain. This supplies a degree-one coverage argument
for this witness only. It is not a public operation and does not qualify
curved/holed pockets or treatment replacement/replay.

Focused validation on the final candidate tree:

```sh
cargo test --release --locked --offline --lib geometric_orientation_certificate
cargo test --release --locked --offline --test embedded_edge_operations one_rectangle_pocket_floor_refusal_is_atomic -- --nocapture
cargo fmt --all -- --check
git diff --check
```

Results: certificate unit tests **3/3**; focused real-pocket candidate/refusal
**1/1** (69.54 s); rustfmt and diff checks pass. The 12-pocket corpus and full
qualification were not run. The API still refuses the actual floor edit
atomically; no successful public termination, replacement, or replay is
claimed. The test-only code checkpoint is commit `102623a` (`Capability: audit
pocket-floor W/F/R candidate [skip ci]`). This journal confirmation is a
follow-up documentation commit on `luna/native-pocket-termination`; `main` was
not changed.

2026-12-02 follow-up: the focused test now also extracts the complete planar
`pocket_floor` face and the edited fold's lower terminal face. It confirms an
exact projective match (up to orientation) between their curved co-edges;
`pocket_floor` remains the full upper face domain of its persistent parent.
`cargo test --release --locked --offline --test embedded_edge_operations
one_rectangle_pocket_floor_refusal_is_atomic -- --nocapture` passes **1/1**
(68.61 s); `cargo fmt --all` was applied. This remains a test-only oracle; the
public transaction and runtime proof are still open.
