# Claim: interface comparison work on two perforated sweeps

**Pass for the four specified observations only.** Replaying all exact
link comparisons including the two parent lookups took more than half the
calling-thread CPU time of building the section and lifting it in each row.
These are separate runs of work on the same body, **not** a profiler's
exclusive percentages or a predicted speedup.

[Protocol](../plans/2026-12-22-station-sweep-cost.md) and [driver](../../tests/station_sweep_cost.rs),
frozen `ef191afb0415da32f9256fdfe33996eeea638126` on `fdc88db1`. Single run
2026-12-22, 11:20–11:26 CET, Linux x86_64, Intel Core Ultra 5 228V,
rustc 1.99.1, LLVM 23.1.1. The protocol commands ran in order, exit 0
for both builds. Development control separate. T3 ran concurrently;
`iter` here is opt-level 0, not Cargo's default debug profile. No retest.

## Timings

Seconds, CPU except last column. A: regular section. B: tangent sweep of
the prepared section. C: replay `validate_structure`. D: replay just the
interface loop. Wall is A+B only. [Original records in ns](station-sweep-cost.tsv).

| Build | Holes | A | B | A+B | C | D | D/(A+B) | Wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| release | 6 | 0.150 | 4.095 | 4.245 | 3.117 | 2.520 | 59.36% | 5.176 |
| release | 12 | 0.355 | 11.600 | 11.955 | 8.842 | 9.032 | 75.55% | 16.678 |
| unoptimized | 6 | 0.878 | 25.650 | 26.528 | 19.539 | 19.157 | 72.21% | 34.262 |
| unoptimized | 12 | 2.022 | 73.427 | 75.449 | 57.573 | 56.552 | 74.95% | 77.849 |

C repeats work in B, D repeats work in C. **Do not add** C or D to
construction. D even exceeds C in the twelve-hole release row. This is
consistent with independent, noisy timings; no estimate of dispersion is
available. In particular these data do not reproduce the external 181 s
observation, which lacks an identical input, environment and timed scope.

## Checks outside timing

Both two-bend sweeps have the same counts and serialized bytes across
builds, certified closed spans and κ₂ ≤ 50. Counts of compared cells agree
between structure and link replay. Source volumes integrate arc lengths
against the exact section area and first moments. Release volumes use
independent 12-point tensor Gauss integration of the stored nets; both
meet the pre-existing `oracle::close` criterion with positive determinants
at quadrature nodes. No mechanics conclusion.

| Grid | Parents | Spans | Controls | Compared cells | Source mm³ | Integrated mm³ | Body JSON SHA-256 |
|---|---:|---:|---:|---:|---:|---:|---|
| 3 × 2 | 40 | 4345 | 36888 | 6241 | 454883.34987873037 | 454883.3498787085 | `80c9d36ce778b1e032e0b4bab0899d61715586c3bd2a6baf4694c80cb63bd730` |
| 4 × 3 | 73 | 11236 | 94998 | 16218 | 1039208.7955828438 | 1039208.7955818473 | `398f033d014d2efd598774dcf00323f9283c829fa4ca2d6a3be79e6891645ef5` |

## Next engineering check, not a measured result

`stations/store.rs` calls `NurbsBody::validate_structure` during the lift.
In `nurbs_interface.rs`, each link's `face_pieces` extracts the parent
before selecting the face; `covering_piece` searches pieces per common
cell. Neighbours may revisit the same parent many times. A bounded cache
local to one validation, or direct boundary extraction, is worth testing
before altering the planner. The experiment does not distinguish these
costs from exact restrictions and homogeneous comparisons. Preserve all
coverage, orientation, budget and trace mismatch checks, including partial
joins. No optimization or change to the original station claims here.
