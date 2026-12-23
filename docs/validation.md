# Validation cadence

## Purpose

Use a short feedback loop while building the geometry kernel, and keep the
exhaustive evidence for capability and scientific milestones. These tiers
change how often test campaigns run. They do not change the geometric
certificates, atomicity checks, or validity refusals performed by a kernel
operation.

Time budgets are warm-cache targets. Cold compilation and installation of
optional tools are recorded separately. They are targets to measure, not
claims that every machine meets them.

## Four tiers

| Tier | Command | Routine scope | Warm target |
|---|---|---|---:|
| T0 | `make check-dev` | Rust formatting and focused library tests | < 15 s |
| T1 | `make check-fast` | T0 plus representative parent, interface, classification, treatment and refusal cases | < 60 s |
| T2 | `make check-integration` | T1 plus replacement and atomicity workflows; use plugin tests when the adapter changed | < 3 min |
| T3 | `make check-full` | Full seeded corpora, long transaction sequences, published geometry, historical replay, STEP and mechanical campaigns | No routine limit |

`make check` remains available as a compatibility alias for T2. Run T3 at a
capability or scientific milestone, or when requested. The edge-generality
workflow is manual. Documentation and license checks can run automatically.

T0–T2 use a few deterministic cases selected for mathematical diversity:
convex and re-entrant geometry, rational and non-rational frames, reversed
orientation, changed knot layouts, storage limits and atomic refusals. The
full 50-case family generators, 200-transaction sequences, published recipe replays
and convergence campaigns remain available to T3. Tests that preserve a
reproduced bug stay in the narrow tier that covers the affected code.

When changing code outside the current native NURBS edge path, add the
corresponding focused tests to T1/T2 or run them explicitly and record the
command. Set `CHECK_PLUGIN=1` for `make check-integration` when changing the
SolidCraft adapter, or run `make check-integration-plugin` directly.

## Development loop and the generality sweep

- `cargo test --profile iter ...` uses `[profile.iter]` (release
  optimization, incremental compilation, 256 codegen units): a test rebuilds
  in about 11 s after a source edit instead of about 2 min 30 s in release.
  Tiers T2 and T3 keep the release profile.
- Use a Cargo target directory private to each worktree and do not edit
  sources while a test command of that worktree is running. The routine
  Make targets respect an explicit `CARGO_DEV_TARGET_DIR` first, then
  `CARGO_TARGET_DIR` when set, and otherwise use that worktree's `target/`.
- `tests/edge_generality_sweep.rs`: `edge_generality_sweep_t2` is part of
  T2 (about 11 s); `edge_generality_sweep_full` (ignored, part of T3, about
  21 min on 8 cores) runs 24 generated bodies in parallel
  (`EDGE_SWEEP_THREADS`), can be restricted (`EDGE_SWEEP_CASES=6,20`) and
  resumed (`EDGE_SWEEP_RESUME=1`, only with the same source fingerprint).
  Report: `build/edge-generality/<label>.txt`. Obligations and diagnostics:
  [resumption guide](plans/2026-12-04-hard-problems-handoff.md).

### Comparing production changes

For the manual GitHub workflow **Edge-treatment generality gate**, select the
branch to review and set `base_ref` to the commit immediately before the
changes. Use the full SHA for a reproducible check. For a merged PR on
`main`, the merge commit's first parent covers the changes introduced by
that merge when the selected HEAD is the merge commit.

The workflow resolves the base to a commit and requires a strict ancestor
of the selected HEAD. It rejects missing, unknown, unrelated or identical
revisions. A valid documentation-only change can have no Rust additions.
This check scans production changes for policy violations. The Rust tests
in the tiers above exercise the geometry.

For a **local** review, run `EDGE_GENERALITY_BASE=origin/main make check-edge-generality`.
The local script compares tracked working files against the merge base.
It can check uncommitted changes even when HEAD equals the base.
On a clean checkout of `main`, choose an earlier base to review committed work.

## Native aperture and perimeter checks

For a quick public workflow on generated apertured stock, run
`cargo test --release --test spline_stock_edge_sweep spline_stock_edge_sweep_t2 -- --exact`.
The reduced sweep also runs in T2. It exercises native transactions, fixed
parent identities, analytical bevel loss, exact replay and atomic refusals.

To reproduce the two generated families independently of other T3 campaigns:

```sh
cargo test --release --test spline_stock_edge_sweep spline_stock_edge_sweep_full -- --exact --ignored
cargo test --release --test rational_through_stock variable_weight_apertures_cover_fifty_generated_profiles -- --exact --ignored
```

The first requires a complete four-edit history at each of three sizes on
each stock. The second varies positive spline weights and tangent lengths,
alternates upper fillets and lower chamfers, and checks removed volume using
an independent enclosure of the source perimeter. The separate scalloped
regression exercises a change in curvature sign and circumferential knot
insertion within an existing parent. For interactive latency, run
`cargo run --release --example native_edge_timing` and report desktop time
separately.

## Reusing validation receipts

`scripts/validation_receipt.py` wraps each check used by the routine targets.
It stores receipts and logs below the repository's common Git directory, so
linked worktrees share them. A receipt records:

- the Git tree and a content hash that includes tracked edits and
  non-ignored untracked files;
- Cargo lockfiles and applicable Cargo configuration files;
- the exact argument vector, Rust/Cargo/Python toolchain, installed Python
  package fingerprint, relevant environment and target configuration;
- start time, duration, exit status and the SHA-256 of the full command log.

Only a successful receipt with an identical fingerprint is reused. Failed
runs are logged but always execute again. Cache hits name the original log;
add `--replay-cached-log` to the wrapper to print it. Use
`make check-full VALIDATION_NO_CACHE=1` (or `--no-cache` on the wrapper) when a
command depends on external or ignored state that is not represented by its
inputs. Do not treat a cached receipt as a new independent measurement.

Override the T0 test substring when editing another module, for example
`make check-dev CHECK_DEV_FILTER=exact::nurbs`. The default focuses on the
current edge-span unit tests; T1 broadens coverage to representative native
geometry and request suites.

The routine targets pass the resolved directory through `--target-dir`.
An empty override is treated as unset. To check the selected paths
without compiling, run `make -n check-integration CHECK_PLUGIN=1`.
Keep explicit output paths private to each worktree. Only the validation
receipts and logs use the common Git directory. Exhaustive legacy targets
keep their usual paths because some scripts consume `target/` directly.

## Optional individual-test profiler

Existing logs record test-binary totals, not individual test-case durations.
The optional `make profile-tests` target uses `cargo-nextest` to emit JUnit,
then writes `build/test-profile/top20.md` and `.json` with per-test durations,
the tree fingerprint, toolchain and environment. It runs the Rust test suite,
so use it only when refreshing the T3 timing profile. `cargo-nextest` is an
optional local tool and is not required by the routine targets or CI.

## Existing timing evidence

The table below ranks the largest available test-target durations. It combines
historical release and debug logs from
`docs/cad/embedded-edge-operations/native-combined-run.txt`,
`docs/cad/embedded-edge-operations/repository-check-run.txt` and
`docs/cad/embedded-edge-operations/integration-results.json`. These runs used
different profiles and are not a controlled benchmark. They do not provide a
true top 20 of individual Rust test cases; `make profile-tests` produces that
report when nextest is available.

| Rank | Test target | Recorded duration | Profile |
|---:|---|---:|---|
| 1 | `embedded_edge_operations` | 649.53 s | release |
| 2 | `curved_skeleton` | 148.90 s | debug |
| 3 | `embedded_edge_preparation` | 123.40 s | release |
| 4 | `embedded_edge_multilayer` | 41.75 s | release |
| 5 | `crossed_bending` | 36.55 s | debug |
| 6 | `conforming_bending` | 18.33 s | debug |
| 7 | library tests | 12.68 s | debug |
| 8 | `nurbs_volume` | 7.34 s | release |
| 9 | library tests | 7.22 s | release |
| 10 | `edge_profile_preflight` | 3.88 s | release |
| 11 | `nurbs_fold_edit` | 3.62 s | release |
| 12 | `edge_request_preflight` | 3.62 s | release |
| 13 | `automatic_convex_rings` | 2.52 s | release |
| 14 | `counterbores_audit` | 2.10 s | release |
| 15 | `embedded_edge_templates` | 1.84 s | release |
| 16 | `bracket_mechanics_session` | 1.66 s | release |
| 17 | `box_cylinder_boolean` | 1.36 s | release |
| 18 | `native_nurbs_body_views` | 1.17 s | release |
| 19 | `nurbs_parent_interfaces` | 0.97 s | release |
| 20 | `adaptive_traction` | 0.63 s | release |

The recorded slow cases include the 50-plate public edge workflow, the
multilayer pocket workflow, 50-source preparation, and the seeded curved
Boolean sketch corpus. Their individual durations have not yet been measured.

## First local measurement (2026-12-02)

The focused T0 library filter passed all 20 tests. The final successful
receipts record 6.17 s for those tests and 4.25 s for formatting. T1's six
exact cases took 1.81 s total. T2's additional replacement/atomicity cases
took 0.52 s and 1.63 s. Their summed step durations are 14.39 s, within the
proposed warm budgets. This is a sum of per-step receipt durations, not a
separate wall-clock benchmark. The final `make check-integration` reran all
three tiers and passed 20 T0 unit tests, six T1 cases and two additional T2
cases.

A cold Rust build in this linked worktree took about 142 s before the shared
target cache used by that historical run was warm. Current routine targets
use worktree-private outputs as described above; this older timing is not a
measurement of the new directory policy. That setup cost is reported
separately from the warm test budgets. `cargo-nextest` was not installed for
that run, so no individual-test
top-20 timing report or internal phase attribution (model reconstruction,
certification, quadrature, STEP export, replay) has been produced yet. The
optional profiler target is ready for a deliberate T3 timing refresh; existing
measurements rank test binaries only. No owner decision is needed for routine
development; individual timing is deferred until the optional tool is
installed for a T3 profile refresh. The proposed 80–95% reduction remains an
objective, not a measured result: the current comparison uses a deliberately
smaller test scope than the historical exhaustive campaigns.

## Independent T3 verdicts

Run `make check-full VALIDATION_NO_CACHE=1` from a clean checkout for
integration. The outer validation receipt still covers the **whole** run.
The [suite driver](../scripts/qualification_suites.py) preserves the 89
leaf commands from PR 308, in order, as 18 serial suites. It adds only
`--no-fail-fast` to the broad Cargo discovery step. This also separates
Python discovery from a Rust failure. No concurrency: prerequisites and
files under `build/` and `target/` are shared. Dependent commands inside a
suite still stop on failure. The common axial audit runs once as before.

Each fresh run creates `build/t3/<run>/summary.json` and one log per suite.
An ordinary failure is retained, later suites run, and the aggregate fails.
A source change (including a different HEAD on the same tree) aborts the
run. Interrupted, incomplete and dirty runs cannot qualify. Per-suite logs
are diagnostic, not credits to mix across attempts. There is no resume or
choice of a smaller T3. The driver's tests simulate failures and compare
the expanded command list to the pre-split baseline, not to an abbreviated
manifest. They do not execute T3 themselves.
