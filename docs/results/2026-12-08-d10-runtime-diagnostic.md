# D10 through-cut runtime diagnostic

## Claim and conclusion

This diagnostic checks whether the D10 through-cut regressed between
`6946719ad014431ed5b10a96063de84a766e555f` and the STEP orientation candidate
`4b18dac7d505254195e0f63120e79c419f67c7e6`.

The earlier `1408.3 s` value is not a valid elapsed time for the successful
command recorded beside it: the run used a 120-second external command limit
and returned success. The old harness measured with `time.time()`. The saved
evidence cannot distinguish a wall-clock discontinuity from a timing/log
association error, so the exact cause remains unknown.

Three controlled, unprofiled runs per revision show no D10 cut slowdown:

| Production revision | Through-cut host command (s) | Median / range |
| --- | --- | --- |
| `6946719` baseline | 20.3, 20.5, 20.3 | 20.3 / 20.3–20.5 |
| `4b18dac` candidate | 20.0, 20.3, 20.2 | 20.2 / 20.0–20.3 |

All six complete D10 scenarios exited successfully, reported zero workflow
failures, retained 12 native parents, and produced the same final native
volume (`6953.235296 mm^3`). The STEP readbacks were closed and valid. This is a
bounded runtime comparison, not a general performance claim.

## Frozen protocol and environment

The primary protocol was committed before these measurements in
`ca6b13ab60e2f9b292d68678d6d41d9166d76fea`. The timer fix and test are in
`67e1d6e4aedc1a126d86a593bb64d03ec358bb5b`; the equivalent baseline harness
commit is `c81a896e2cd00e5b5534f3a0f14e5ff01af80e1b`.

- Ubuntu 24.04 host, Linux `7.0.0-44-generic`, Intel Core Ultra 5 228V.
- `solidcraft-cli 0.52.0`, `rustc 1.99.1`, `wasm-tools 1.262.0`.
- Release build, shipped plugin limits, 120-second command timeout, 2,400-
  second scenario timeout; no `RUNOP_LIMITS` override.
- Same D10 recipe and parameters, fresh isolated workspace and SolidCraft
  profile for every run. Runs were serial and alternated baseline/candidate.
- Host command time is measured with `time.monotonic()` and includes process
  startup, document loading, plugin installation, the operation, and save.

The profile runs used the same production sources with a harness-only
instrumentation change. Their worktree SHAs were baseline `e762a5f5` and
candidate `4ddb7a0f`; the added commits touch only the headless test harness and
this diagnostic's protocol. The generated WASM package hashes were stable and
match the previously tested package for each production revision.

## Phase profile

One profiled D10 command was run per revision, with
`solidcraft-cli run --timings --profile --profile-out ...`. Profiling overhead
means these single samples must not be compared as benchmark repetitions with
the unprofiled table above.

| Profiled span | Baseline (s) | Candidate (s) |
| --- | ---: | ---: |
| CLI profile wall | 20.451 | 19.863 |
| `plugin.run` command | 19.142 | 18.691 |
| `plugin.run` self time | 17.917 | 17.625 |
| `smlib_record_ordered` total span | 0.755 | 0.756 |
| `file.save_as` | 0.993 | 0.988 |
| `timeline.add` / document evaluation | 1.023 | 0.866 |

The command profile reports `boolean_ms = 0` and tessellation of about 6 ms for
`plugin.run`. Most of the command duration is therefore charged to its
`other_ms` bucket. The host trace records roughly 0.76 s in
`smlib_record_ordered`, but does not expose a span that separates the Rust
trivariate computation running inside the WASM plugin from plugin runtime and
host glue. The remaining 17.6–17.9 s is not safely attributable to one of
those layers from this trace alone. The STEP orientation change does not
explain the duration: the measured command is the through-cut, before the
later STEP export, and the two package runs have the same native outcome.

The next useful diagnostic, if this path is optimized, is a scoped timer in
the plugin/kernel boundary around `feature.through_cut`, followed by stage
timers inside the section-rebuild path. No optimization, limit change, or
certificate change was made here.

## Generic plugin-test comparison

The same `solidcraft-cli plugin test <package> --require-cases --json` command
gave the same result on baseline and candidate: 3 passed, 11 failed, 0
skipped. The failures are default-entry cases without their required sketch,
body, or active FieldCraft desktop bridge. The targeted D10 acceptance passed
on both revisions. These generic harness failures are not a regression from
the STEP orientation change.

## Commands and preserved artifacts

The relevant commands were:

```text
python3 -m unittest test_runop.py
WASM_TOOLS=<pinned wasm-tools> RUNOP_PROFILE_COMMAND=d10-3 scripts/headless_plugin/s4_step_acceptance.sh <fresh-workspace> <pinned wasm-tools>
solidcraft-cli plugin test <package> --require-cases --json
```

`test_runop.py` ran 2 tests successfully. Both profiled D10 acceptance runs
completed with exit code 0; the six unprofiled runs also completed with exit
code 0. The profile harness was tested with the focused Python test before
profiling.

Raw runs and receipts were retained outside the repository:

- Unprofiled runs: `/tmp/sct-d10-perf-B1`, `B2`, `B3`, `C1`, `C2`, `C3`.
- Profiled baseline: `/tmp/sct-d10-profile-base`.
- Profiled candidate: `/tmp/sct-d10-profile-candidate`.
- Generic plugin-test logs: `/tmp/sct-d10-plugin-tests-base` and
  `/tmp/sct-d10-plugin-tests-candidate`.

Profile artifact hashes:

| Revision | Artifact | SHA-256 |
| --- | --- | --- |
| baseline | Chrome trace | `a581335dcb5b060d3ccad70c1e56ed5f8857cb3d402e54ad0c53adbfa0550455` |
| baseline | profile stderr/table | `e83c1fa207af957153be644699629fb11987d14198634835c428ad9c9ee361e4` |
| candidate | Chrome trace | `bd656815d650989f9390fe5b7a2c0f76cfa892fc4bad4cc80aacc8156389b062` |
| candidate | profile stderr/table | `1baea1475b5dd019e71e50d2cec0eab0cdc1898e9eeeed346c9dfbab16239c5a` |

Both receipts record the same command outcome: cut engine `section_rebuild`,
partition `repartitioned`, reason `through_cut_parent_treated`, and 12 native
parents. The source and final operation audits passed. STEP export and SolidCraft
and OCCT readbacks passed with one valid closed solid.
