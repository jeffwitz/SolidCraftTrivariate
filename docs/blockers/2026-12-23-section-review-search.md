# The protected polygonal search does not cover all review inputs

**Capability / development only · 23 December 2026.** Keep D8. No default
switch, publication claim, waiver, solver admission or held-out draw.

## Observations

External `jobs.json` SHA-256
`34db5790f959181bd3ad78ce9661074522bead1d11ac3cfd7ac3e72d652e33fb`.
The 230 exposed examples were designed by the reviewer, not sampled for
qualification. Reran the #319 sources, both proposals separately, then
`1bacd965` through `section_census P3` with the independent `search.audit`
oracle. Every combined probe matched its separate result (including
refusal records). Of 230 inputs, 198 native bodies were identical to the
baseline, 7 changed, 13 were recovered, 12 still failed. There were 4,427
wall pieces in the 218 audited bodies. All counts below exclude the
previous 502-input development set.

| Group | #319 A+B / C / refused | Combined A / B / C / refused |
|---|---:|---:|
| Familiar families | 150 / 0 / 0 | 134 / 16 / 0 / 0 |
| Reentrant openings | 6 / 5 / 9 | 18 / 2 / 0 / 0 |
| Oblique stock | 16 / 0 / 4 | 8 / 12 / 0 / 0 |
| Concave stock | 14 / 2 / 4 | 7 / 7 / 2 / 4 |
| Many openings | 11 / 1 / 8 | 3 / 8 / 1 / 8 |

For the 40 reentrant-opening and oblique jobs, cyclic shifts and oblique
similarity copies were checked on the respective isolated proposals.
Read the same bodies with the separate exporter `5281264a`, not a joint
build: OCCT accepted 40 design-edge and 40 conforming STEP files with one
valid solid and shell. Maximum volume discrepancy below 3e-10 mm³, centroid
component below 2e-13 mm against the drawing. No STEP substitution.

## Obstruction and decision boundary

The existing guarded rays, chords, slides and bridge attempts did not find
plans for `concave-n{4,5,7,14}` and `many-n{3,5,6,10,13,14,15,19}`. All
12 stopped at `BudgetReached`, **not** a proof of geometric impossibility
or exhausted placements. Historical footprint construction is not a
solution to this quality gap: all 12 exceed the physical ceiling there.

A separate diagnostic on `d71d1d73` continued the remaining quality and
physical storage checks for the 15 sampled trials rejected by the reserve
check. It did not submit any of those results and reproduced all five
original refusal records exactly. D8 runs before the final map checks.

* `many-n3`, `many-n6`, `many-n10`: 2, 1 and 2 such trials, respectively;
  all five also failed angle checks.
* `concave-n4`: four such trials otherwise C, minimum 32 spans, physical
  ceiling 42 and angular ceiling 31. P1's displayed comparison has 48 spans.
* `many-n15`: six otherwise B, minimum 348 spans, physical ceiling 44 and
  angular ceiling 11. P1's displayed comparison has 428 spans.
* No D8 rejection occurred in the other seven logs. Retrying the same
  candidates without D8 would not solve these ten remaining cases.

**Request to owner before any change of policy:** keep automatic reserves
mandatory (recommended), or authorize an explicit, recorded, user-visible
exception for a prospective reserve only? A budget stop must not be
presented as proof that no guarded arrangement exists. Never waive an
explicitly requested treatment. No exception implemented. Before another
layout strategy, review which unreached placements or residual-face cuts
could address these groups without another closer. Retain all refusals as
development controls; neither use the held-out set nor specialize a route.

## Physical ceiling is not the search grade

On the 80 new-type examples the historical route built all 80, but the
independent physical ceiling test passed on 32. The two corrected proposals
in `1bacd965` retained all 32 below or at 50 (24 A and 8 B) and brought
another 36 below or at 50 (12 A, 21 B, 3 C). This does **not** make a C
plan an A or B plan. `concave-n8` has angle ceiling 35 and 34→136 spans;
`concave-n11` has ceiling 8 but 51→212 spans, above fourfold; `many-n12`
has ceiling 21 and 148→604 spans. The 12 misses remain misses. Only the
40 oblique and reentrant-opening examples have also passed the [combined
restart check](../capabilities/section-replay.md#combined-restart-check-on-the-two-external-families).
