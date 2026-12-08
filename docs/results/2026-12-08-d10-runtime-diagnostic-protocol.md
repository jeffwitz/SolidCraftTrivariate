# D10 through-cut runtime diagnostic protocol

## Claim under test

Determine whether the reported 1,408.3-second D10 through-cut duration is a
real SolidCraft command regression between `6946719` and the STEP orientation
candidate, or an invalid wall-clock measurement. This is a narrow diagnostic,
not a performance qualification or optimization claim.

## Frozen revisions and workload

- Baseline: `6946719ad014431ed5b10a96063de84a766e555f`.
- Candidate: `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- Workload: `scripts/headless_plugin/s4_step_acceptance.sh` and its D10 path
  in `scripts/headless_plugin/s4_d10.py`, generated from the same recipe code
  and parameters for every run.
- Primary measurement: the through-cut `solidcraft-cli run` invocation,
  including process startup, document load, plugin install, sketch/cut steps
  and save, as reported by the harness. Other command durations and the total
  scenario duration are secondary.
- Each run must complete the same D10 assertions and report the same native
  body/operation outcome. A timeout or failed operation is not a timing sample.

## Environment and controls

- Use one machine, serial runs, the same power state and no unrelated build or
  geometry workload during the measurement block.
- Record OS/kernel, CPU, `solidcraft-cli`, `rustc`, `wasm-tools`, Cargo profile,
  and the source SHA for every run.
- Use `solidcraft-cli 0.52.0`, `rustc 1.99.1`, pinned `wasm-tools 1.262.0`,
  release build, shipped plugin limits, no `RUNOP_LIMITS`, 120 seconds per
  host command and 2,400 seconds per scenario. Do not override these values.
- Apply the same harness-only monotonic timer change to both source revisions.
  Record source revision separately from the harness revision.
- Run three repetitions per revision, in order baseline, candidate, candidate,
  baseline, baseline, candidate. Build each revision in an isolated worktree;
  use fresh empty acceptance workspaces and isolated SolidCraft profiles.
- Preserve raw logs and receipts outside the repository. Report every sample,
  median, range, failures/timeouts and any environment interruption; do not
  discard outliers without a recorded cause.

## Interpretation limits

The host command duration is end-to-end and does not isolate native kernel
time from WASM, process startup, plugin installation, document IO or STEP
serialization. If a repeatable regression remains, a second protocol must
instrument those phases before any optimization. No plugin limits, geometric
certificates or acceptance criteria may be changed in this diagnostic.

## Preliminary evidence recorded before reruns

The existing 1,408.3-second entry was produced by `runop.py`, which measured
`time.time()` while the acceptance wrapper explicitly reported a 120-second
per-command timeout and returned exit code 0. The Python subprocess timeout
uses a monotonic clock. Therefore 1,408.3 seconds cannot be accepted as a valid
elapsed duration for that successful command; a wall-clock discontinuity or
misassociated log value is likely. This protocol replaces that datum with
monotonic measurements before comparing revisions.
