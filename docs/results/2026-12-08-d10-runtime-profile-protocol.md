# D10 command phase-profile protocol

## Claim under test

Locate the host-command phases that dominate the D10 through-cut on the
baseline and STEP-orientation candidate. This is diagnostic only. It does not
authorize optimization, changes to plugin limits, or changes to geometry
certificates.

## Frozen revisions and workload

- Baseline production source: `6946719ad014431ed5b10a96063de84a766e555f`.
- Candidate production source: `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- Both source trees use the same harness-only monotonic timer change from
  claim commit `67e1d6e4aedc1a126d86a593bb64d03ec358bb5b`; the baseline copy is
  commit `c81a896e2cd00e5b5534f3a0f14e5ff01af80e1b`.
- Workload: the `d10-3` command in `scripts/headless_plugin/s4_d10.py`, with the
  same generated starting document, recipe, plugin package procedure, and
  command parameters as the frozen runtime protocol.
- Exactly one profiled run is made per production revision, serially, in a
  fresh isolated workspace and SolidCraft profile.
- Profiling is enabled only for the `d10-3` command. Probe, setup, and other
  commands remain unprofiled.

## Controls and interpretation

- Keep the original shipped WASM and host limits, 120-second command timeout,
  and 2,400-second scenario timeout. Do not set `RUNOP_LIMITS`.
- Record host wall time separately from the `--timings` command durations and
  the `--profile` per-span table/Chrome trace. Profiling overhead makes these
  measurements unsuitable for comparison with the unprofiled A/B medians.
- Preserve each raw acceptance log, JSON result, profile table, and Chrome
  trace outside the repository. Record SHA-256 hashes in the report.
- Report whether the trace separates WASM execution from native Rust work. If
  it does not, say so explicitly; do not infer an internal WASM/native split.
- A timeout or failed operation is not a timing sample. The output body,
  operation result, native audit, and STEP readback must match the unprofiled
  successful workload before interpreting the profile.
- No optimization or limit change is part of this protocol.
