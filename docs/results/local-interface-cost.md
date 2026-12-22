# Claim: validation-local interface reuse on two held-out sweeps

**Pass for these two paired observations only.** [Frozen protocol](../plans/2026-12-22-local-interface-cost.md),
`440c03c0590f43eac2e8aad363a20bad6c323ff6`, 2026-12-22. The baseline
is `4b5ab79049a8bb0d313cae80bd40a89913c9dd0b`; the after tree is the
freeze (identical Rust, fixtures and tests to `b0fca154`). The only kernel
change is validation-local extraction reuse and common-cell indexing.
[All six rows](local-interface-cost/paired-rows.tsv) include the seeds,
CPU and wall nanoseconds, counts, integral checks and body SHA-256 values.

Seconds, before → after. Construction is A+B. C is a separate structure
validation and is **not** to be added to or subtracted from A+B. D times
standalone pairs without a body-wide cache and is not a gate.

| Openings | Construction CPU | C CPU | D CPU | Construction wall |
|---|---:|---:|---:|---:|
| 2 (development) | 0.553 → 0.342 | 0.380 → 0.185 | 0.359 → 0.284 | 0.671 → 0.390 |
| 6 (held out) | 5.989 → 3.515 | 4.572 → 2.301 | 4.386 → 3.252 | 6.180 → 3.528 |
| 12 (held out) | 32.668 → 24.768 | 22.001 → 14.269 | 23.082 → 20.442 | 38.695 → 24.853 |

Both calling-thread endpoints decreased strictly on both reserved inputs.
All three pairs have byte-identical body JSON, identical parent, span,
control and compared-cell counts, certified condition and positive sampled
Jacobians. The independent analytic and tensor volumes passed the original
`oracle::close` test. The held-out pairs compare 6,216 and 37,418 cells.

## Execution

Linux x86-64, Intel Core Ultra 5 228V, rustc 1.99.1 (`58cf8f9c3`), LLVM
23.1.1. Separate clean trees, release, locked offline, two build jobs,
incremental disabled. Both builds completed before measurement (10m24s,
8m01s). Ran the exact [driver commands](../plans/2026-12-22-local-interface-cost.md)
once per tree in the specified order. Development before/after: 1.74/1.18 s;
held out before/after: 121.08/82.72 s for the complete test processes.
No errors, missing rows, retries or substitutions. T3 ran concurrently;
there was no CPU affinity control. Wall time is diagnostic only.

These paths have half tangents 1/2 and 2/3, **not** the near-44° storage
counterexample. This does not isolate the two implementation changes or
establish interactive latency, memory cost, edit time or a general speedup.
