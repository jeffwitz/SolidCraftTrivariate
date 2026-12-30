# Full kernel and paired release checks

See the [current gates](../validation.md). The qualification of PRs 370–384 used the full T3.

## What took time

[Run 52372178162](https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/52372178162) started against b0b63df71 and passed on bce9af53d. Times below are observations from that run, including independent builds on different runners.

| Concurrent job | Wall time | Rust log detail |
|---|---:|---|
| Rust A | 26 min 34 s | 80 test targets and 74 examples |
| Rust B | 49 min 53 s | 162 test targets plus documentation tests |
| Generality | 26 min 54 s | Separate generated sweep |
| Python | 15 min 27 s | Independent job |

Three test binaries in Rust B took 930.56 s of test execution combined. The log gives 375.07 s for `embedded_edge_operations`, 316.12 s for `section_bridges` and 239.37 s for `s4_through_cut`. The eight newly added Rust test binaries total 164.20 s. These numbers exclude compilation. Parallel job durations cannot be added to predict elapsed time.

## Full T3 in four groups

The archived log digests matched. There were 242 distinct targets including
doctests and two additional filtered subprocess summaries. Reassigning the
original launches and completions to four logs gave 61, 61, 60 and 60
targets. The 74 example artifacts stay together in A. Recorded test times
were 902.57, 951.13, 951.13 and 951.13 seconds. The separate example
build added 47.56 seconds to A. This is a replay of scheduling inputs.
Compilation, runner availability and actual elapsed time require another
hosted measurement. The generality job alone previously took 26 min 54 s.

Keep all kernel suites. Reserve T4 for paired FieldCraft checks on release
candidates and changed main overnight. The earlier selective proposal is
superseded.
