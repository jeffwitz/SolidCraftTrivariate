# Local closure reuse: development profile

Capability diagnostic, not a held-out cost claim or a migration gate. Freeze
before optimizing. Compare `9bae3a9b` with the first candidate after profiling
on the same machine and private Cargo release target, offline and locked.
No change to the V2 corpus, including the two extra witnesses. Run only the
exposed `section_census/build.py` inputs, in this order:

    plate offset skew-22 margin-29 cluster-7 cluster-22 cluster-37 grid-2 row-24 slit-28 notch-11

Single-threaded `plan_with_bridges` on already parsed exact inputs. Measure
process CPU between entry and return on Linux, excluding parsing, output,
serialization, and independent oracle checks. One untimed warmup per arm,
then three paired runs alternating AB, BA, AB per case. No early stop or
discarding outliers. Record raw CPU, output hash and counts. Use the same
runner and toolchain. Require identical pre/post bodies, full trial order,
reports, strict and winning indices, search stop and refusal states. Recheck
winner maps and material against the independent development oracle. Keep
all failures, including changed refusals, even if timing improves. Report
medians per case and sum of case medians. A change that does not save CPU
on this set or changes a decision is not recommended by this diagnostic.
No claim on other inputs, wall-clock latency, edits, host or mechanics.
