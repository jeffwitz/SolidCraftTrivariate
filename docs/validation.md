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

## Five tiers

| Tier | Command | Routine scope | Warm target |
|---|---|---|---:|
| T0 | `make check-dev` | Rust formatting and focused library tests | < 15 s |
| T1 | `make check-fast` | T0 plus representative parent, interface, classification, treatment and refusal cases | < 60 s |
| T2 | `make check-integration` | T1 plus replacement and atomicity workflows; use plugin tests when the adapter changed | < 3 min |
| T3 | `make check-full` | Full seeded corpora, long transaction sequences, published geometry, historical replay, STEP and mechanical campaigns | No routine limit |
| T4 | Kernel validation, tier T4 | Complete T3 plus paired FieldCraft build and workspace tests | Release candidates and changed main at night |

`make check` remains a compatibility alias for T2. The standalone
edge-generality workflow stays manual. The [kernel workflow](../.github/workflows/kernel-validation.yml)
runs T2 on code PRs, full T3 by dispatch and T4 nightly or by dispatch.
Only plain, non-executable Markdown notes directly in `docs/capabilities/`,
`docs/blockers/`, `docs/plans/` or `docs/STATUS.md` take the lighter PR check.
It retains the policy and driver tests. The merge tree is compared to the base,
including deletions and both sides of renames. The packaged simulation manual,
fixtures under `docs/`, code, configuration or any mixed delta still run T2
and targeted regressions.

## Integration gates

- An isolated, opt-in capability with **no** effect on an existing user path
  can integrate after review, T2 and tests for the changed modules, including
  permanent counterexamples. A passing PR is not a qualified release.
- Require fresh full T3 on the intended integration tree before a default or
  production change (including active STEP, replay or shared semantics),
  a stored-format change, a removal, a change to the qualification gate or
  a qualification milestone. Review the full delta, including dependencies;
  use the stricter gate for mixed or uncertain batches. No automatic merging.
- Run a short independent probe on new, non-reserved shapes per geometry
  batch. Do the full exposed comparisons, STEP and edit report once on the
  combined candidate, not on each intermediate PR. Rerun affected checks if
  that candidate changes. Never consume a reserved draw as a smoke test.
- After a red nightly run, prioritize repair or a reviewed revert on main
  before more features. Deliver only from a green, identified revision.
  A nightly tag is neither a release nor proof of a scientific claim.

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
  T2 and long release campaigns keep their profiles. Broad T3 Rust
  discovery uses `checked` (opt-level 2, debug assertions and checked
  overflow). A test in that process checks both guarantees at runtime.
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

## Column recipes in the published geometry replay

The standalone CLI remains the default. The positive fixtures listed in
`tests/references/column_replay.csv` additionally require the opt-in
`layered_section` example beside the release CLI. Register the source,
expected legacy refusal and exact or bounded mode before running. Require
an intact sentinel and the specified structured legacy diagnostic. Build
the column in a fresh directory, check the presence or absence of movement
certificates and re-export the restored native JSON with `export-host-step`.
Both STEP files must match after timestamp normalization. Do not retry
an unexpected CLI failure through another builder. All other inventory
rows retain their existing audit and admission rules.

## Independent T3 verdicts

Locally run `make check-full VALIDATION_NO_CACHE=1` from a clean checkout.
The [driver](../scripts/qualification_suites.py) runs 19 serial suites,
starting with generality, ordinary Rust and Python tests. It retains the
89 leaf commands of PR 308 and adds the nested column-elasticity library suite,
for 90 leaf commands in total. The checked Rust profile activates the full
24-seed section/history qualification through `T3_CHECKED_PROFILE=1`. A
regression checks the entire expanded list against its original signature and
the documented reordering. Both local and hosted `t3-python` add the same
one-time preparation step (`make t3-python-tools`): build the CLI and five
native helpers in the private worktree before unittest discovers them.
Otherwise a clean checkout silently skips their tests. The plan regression
checks the extra build separately. Use an environment with the [workflow's
Python dependencies](../.github/workflows/kernel-validation.yml) available
**without** `PYTHONPATH`: solver subprocesses intentionally clear it. Only
the test process gets the [linked oracle paths](capabilities/linked-thb.md#integration-checks).
Check the late assembly imports with `make t3-python-imports`. Run
`unittest discover -s tests` before filtering by test ID so the test modules
are resolved as in T3. With a shared local checkout, do not parallelize
campaigns that write in `build/` or `target/`. Each fresh run creates
`build/t3/<run>/summary.json` and one log per suite. Failures are retained;
a change of source or commit stops the run. There is no partial pass.

The hosted job uses twelve [private groups](../scripts/qualification_matrix.py),
not concurrent writers in one checkout. Published geometry and its dependent
cylinder audit stay together. The Python runner builds the required native
helpers first. Independent failures do not cancel the other groups. Inspect
per-suite seconds in the job summary and logs in `t3-<attempt>-<group>`.
Hosted `t3-rust` uses four private checkouts. [Cargo discovery](../scripts/qualification_rust.py)
defines the exhaustive inventory. The [weights](../scripts/qualification_rust_times.csv)
come from run 52372178162 in hundredths of a second. Assign the longest
targets first to the lightest group, charging one second per target for
linking and the observed example build to A. Unseen targets get the mean
weight. B runs the doctests. Every group retains the checked profile,
independent STEP reader and unfiltered libtest runs. The collector checks
the union against Cargo, rejects duplicates, checks every launch and
completion and verifies the example build artifacts. A new workspace
or conditional target requires explicit review. See the four hashes and
times under `results.t3-rust.shards`. The suite time uses the maximum.
Local `t3-rust` still uses one Cargo command.

A full pass requires all 18 successful results and 21 matching hosted log hashes on one
clean commit, base, plan and run attempt. Rerun **all** jobs, not failed jobs
alone. The aggregate verdict is `verdict-<attempt>/verdict.json`.

- Nightly at 01:17 UTC on main: compare to the preceding qualified ancestor
  (initial baseline `931df713`). Only a successful scheduled T4 on main may
  create `qualified/<full SHA>`; never move a tag or resolve a newer HEAD.
  A schedule at exactly that SHA skips the matrix if the same lightweight
  tag already points there. A mismatched tag fails planning. This is not a
  new pass and never skips an explicitly dispatched qualification.
- Manual `Kernel validation`: select the candidate and supply the strict
  ancestor preceding its delta as `base_ref`. This does not create tags.
- Scheduling requires the workflow on the default branch.
  The PR job has read-only permissions. Driver tests and PR checks are **not**
  a hosted T3. Existing campaigns, solver gates and reserved draws are unchanged.


## T4 release candidates and nightly integration

Dispatch Kernel validation with tier T4 and a strict ancestor before
releasing the candidate. A dispatch defaults to T3. The 01:17 UTC
schedule requests T4 on unmarked main. Updating the pinned FieldCraft
SHA in the workflow is itself a kernel revision. The parallel host job
checks both sibling revisions and verifies both Cargo paths to the tested
kernel. It builds desktop and CLI and runs the locked Linux workspace
tests with software Vulkan, plus the ignored native IGA and Hex20 engine
checks. The standalone fork helper retains its distribution pin.
This tests compatibility with the kernel candidate. Confirm the
distribution pin before shipping. No desktop interaction, packaging,
hardware GPU or separate upstream monthly campaigns are implied.

The paired collector checks the complete T3 verdict, base, run attempt,
kernel, FieldCraft and completed host log. Its artifact is
`t4-verdict-<attempt>/t4.json`. A failing companion prevents a T4
verdict and nightly mark. A kernel-only verdict remains identifiable.
