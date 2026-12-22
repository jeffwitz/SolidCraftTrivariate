# Claim: does validation-local interface reuse reduce construction work here?

Prospective **paired observation**, not a guarantee of interactivity, broad
coverage or a change to any previous gate. Compare release builds of
`4b5ab79049a8bb0d313cae80bd40a89913c9dd0b` (before) and
`b0fca154978f090951b561cc3057ae057f6c2f25` (after) in separate clean trees;
the latter may include this protocol only. Between them only parent interface
validation changes in production. Same compiler, CPU, build profile and
`tests/station_sweep_cost.rs`, including `references/stations` and its
independent Guldin and tensor integration checks. Linux. Other tests including
T3 may run concurrently. No CPU pinning. Report wall time, not as an endpoint.

Build both first. For each, one development run (default two openings, no
freeze variable); if both succeed, then **one** fresh held-out run per
build, before then after. Set F to the Git commit of this protocol. The
unchanged driver takes seed S from the first 16 hexadecimal digits of F,
then `grid(S,3,2)` and `grid(S+1 wrapping,4,3)`. No retries, new seeds,
case substitution, post-hoc filtering or reuse of previous draws. Inputs
and path as in the [driver protocol](2026-12-22-station-sweep-cost.md):
three lines, two spatial bends with rational half tangents 1/2 and 2/3.
Not the near-44 degree overflow regression. Per tree and run:

```sh
cargo test --release --locked --offline --test station_sweep_cost --no-run
# STATION_COST_FREEZE unset on development and set to F on holdout.
STATION_COST_OUTPUT="$EMPTY_DIR" STATION_COST_MODE=release \
 cargo test --release --locked --offline --test station_sweep_cost -- \
 station_sweep_cost --ignored --exact --nocapture --test-threads=1
```

Pass **only** if both held-out pairs have strictly lower calling-thread CPU
for A+B (plan and lift) **and** for C (separate `validate_structure` replay)
after the change. D remains standalone pair-by-pair comparison, with no
validation-wide cache, a diagnostic only. Times are not additive across
replays. Require all commands to succeed, byte-identical body JSON, same
parent, span, control and compared-cell counts, certified condition in both,
positive integration samples and independent analytic volumes meeting the
unchanged `oracle::close` check. Retain all rows, errors, hashes, durations
and toolchain. Any missing evidence fails the gate. No inference beyond the
recorded observations or claim about edit cost, memory, or independent causes.
