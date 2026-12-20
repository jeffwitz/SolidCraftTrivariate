# H0 — what does coordinated dyadic splitting actually cost?

**Strict gate failed.** [Protocol and timeout addendum](hex-coordination-protocol.md)
(`4f5943da`, `a55cb346`) · [implementation and replay](../../scripts/experiments/hex_coordination/README.md)
(`c5cced71`, `d4bdd06f`) · [native inventory](curved-hex-inventory.md).
No parent, separator or boundary was moved. These are count assignments on
**only** the spans with a proved local option, not a conforming mesh or solve.

## What was optimized

The full crossing has 735 such spans and 1,458 pairs between them. The 367
single-sided and 365 no-proposal pairs remain open. On the prior revision
449 spans and 821 pairs participate; 211 and 226 pairs remain open. All
current tangential split sets are uniform dyadic; equality after the declared
axis permutation ensures equal parameter stations, with reversal handled by
index reversal. The existing native conformity is a prerequisite. A 3×3
readback disambiguates flips on each declared pair and checks geometry; it
is not an exact new boundary proof. No actual child nets were assembled.

For each cell take every triple proved by the inventory's rational sufficient
κ₂≤50 test (1, 2, 4, 8, 16 per direction; ≤64 children). There are 30,461
and 18,881 options. First minimize the number of pairs where either trace
count differs, then minimize the sum of products at that optimum. Three
budgets per revision, rounded down, **including** unchanged cells. A global
cap is distinct from the per-cell limit. Baseline is the first local choice,
not the cost of a complete mesh. The second input is a related revision,
not unseen after the first formulation. Solver bounds are numerical MIP
bounds, not rational infeasibility proofs for any other menu or geometry.

## Results

Best verified incumbents. Fixed and introduced refer to different links;
remaining = initial − fixed + introduced. Brackets delimit the best lower
bound and verified count when unresolved. Costs of timed-out stages need
not be minimal. `Full` includes the mouth bevel; `prior` does not.

|Body / cap|Children|Fixed|Introduced|Remaining|Changed cells|Increased sheets|Max axes|Hops|Path mm|Span mm|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Full local|2569|–|–|253|0|–|–|–|–|–|
|Full 1.25×|3207|158|6|101|309|38|51|20|105.60|54.10|
|Full 2×|5132|206|4|[49,51]|464|45|60|21|75.53|54.10|
|Full uncapped|15641|244|0|9|687|41|104|24|75.53|54.10|
|Prior local|1813|–|–|128|0|–|–|–|–|–|
|Prior 1.25×|2264|76|3|55|202|32|45|22|64.74|35.18|
|Prior 2×|3583|101|0|27|288|31|50|19|49.39|35.25|
|Prior uncapped|10702|122|0|6|404|27|104|24|60.70|45.26|

![Changed centres and graph paths](hex-coordination/propagation.png)

**Propagation**: a sheet connects cell-axis nodes through their corresponding
tangential direction on fully matching pairs. Include any sheet containing an
axis increased over the local choice, and all its carriers even when their
axis was already refined. Maxima across sheets are independent. Hops and mm
are graph diameters (shortest paths, the latter weighted by centre to common
face centre to next centre). The plot connects centres directly for readability.
Span is the largest straight centre separation. The full uncapped result
reaches 50.93% of the control-box diagonal, not an assertion that the entire
body was traversed. Sheet length was *measured*, not optimized. An equal-cost
solution may propagate differently.

**Interpretation.** Even without a global cap the best full assignment costs
6.09× the local count, changes 687/735 carriers and leaves nine conflicts.
Only **one** pair on either model has disjoint sets of tangential pairs in
isolation (ledger indices 1368 full and 767 prior). This already forbids
strict closure of the admitted subset. The additional disagreements are
collective, not evidence that each of the eight other individual links is
intrinsically impossible. No proof of impossibility after changing the maps,
tightening the enclosures or allowing transitions. Do not spend the extra
children on global propagation by default. Local transitions or replacement
cavities are needed before field extraction. No inference on mechanical error.

## Numerical controls and timeouts

* Column formulation: one binary per triple; threshold differences between
  adjacent axes share a single continuous mismatch flag on each pair.
  The initial full runs reached 120 s at 395, 243 and 1,071 **verified**
  conflicts (uncapped, 1.25×, 2×), not optima. Unoptimized flag slack on the
  last incumbent gave an even larger objective. The prior 1.25× conflict
  objective reached 55; its secondary cost stage timed out without a new
  incumbent. These results remain in the archive.
* Equivalent retry: twelve monotone bits per cell (four per axis) encode log₂
  counts. Exclude boxes covering exactly the forbidden triples; check every
  truth table. At integer sum s the maximum of the secants through neighbouring
  samples of 2^s gives exactly its value. This epigraph gives the budget and
  price. Absolute differences of corresponding threshold bits activate one
  shared flag. The retry solved both unrestricted stages. Full 2× timed out
  at 51 vs bound 49; prior 1.25× at 55 vs 54 (the column result closes the
  count gap, not the cost). Full 1.25× closed the conflict count at 101; the secondary
  price timed out at 3,207 with a lower bound 3,195.98 (rounded).
* Fifty generated four-cell systems with cyclic constraints and axis swaps
  checked both formulations against enumeration. Empty budget and path
  controls passed. Separate readback verifies allowed triples, the price and
  each reported conflict by direct tuple comparison. No stiffness test or
  production integration. [All original and retry assignments](hex-coordination/).
