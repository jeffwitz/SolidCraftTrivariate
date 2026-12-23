# P0: one volume test for four builders

**Development only** on `931df713` plus the offline [census](../../capabilities/section-census.md).
No reserved seeds. No catalogue or production changes. The two additional
witnesses `plate` and `offset` (nearest-wall counterexample) are never in
the denominator. Input and method are those of the owner's 23 December V2.

| Route / 500 | Bodies | Regular | Angular ≤10 | Planar ≤50 | Volume ≤50 | Parents | Spans |
|---|---:|---:|---:|---:|---:|---:|---:|
| legacy blocks | 500 | 500 | 295 | 375 | 375 | 8264 | 8264 |
| native rings | 476 | 473 | 281 | 273 | 265 | 4824 | 9335 |
| L1 at recipe height | 494 | 494 | 367 | 452 | 410 | 5835 | 9601 |
| contact experiment | 419 | 419 | 321 | 419 | 419 | 4443 | 4443 |

Totals include **all** returned bodies, not just passes. Every returned
body passed the material and native reopen checks. The rings have one
or more singular corner lines on `cluster-27`, `unequal-2`, `unequal-21`;
this is consistent with D4, not a regular pass. They refused 18 uncertified
patches and six separations. L1 refused the same six separations. The PoC
used 244 uniform placements including both witnesses, then 128 slides and
49 redistributions, with 81 empty searches. No result admits mechanics.

**Correction:** the old union of 473 compared L1's *planar* pass with a
*volume* pass. The comparable unrefined volume union is **464**, not 473.
All four together give 482: 18 further cases have only the legacy pass.
The 21 legacy `corner_supported_footprint` cases all fail the volume bound.
No union is a planner. The earlier tensor estimates (479 at factor 4, 487
at factor 16) are not unrefined measurements; recheck after P1 insertions.

| Family (50 each) | Legacy | Rings | L1 | PoC | L1 or PoC |
|---|---:|---:|---:|---:|---:|
| cluster | 40 | 1 | 23 | 36 | 41 |
| grid | 40 | 17 | 34 | 50 | 50 |
| margin | 29 | 22 | 44 | 50 | 50 |
| notch | 50 | 28 | 40 | 0 | 40 |
| occluded | 50 | 35 | 50 | 50 | 50 |
| row | 50 | 50 | 50 | 50 | 50 |
| skew | 18 | 31 | 45 | 50 | 50 |
| slit | 0 | 16 | 26 | 33 | 33 |
| symmetry | 48 | 49 | 50 | 50 | 50 |
| unequal | 50 | 16 | 48 | 50 | 50 |

| Witness | Legacy | Rings | L1 | PoC |
|---|---|---|---|---|
| cluster-49 | 12 / 20 | 22 / 70 | 43 / 241 | 11 / 11 |
| skew-34 | 99 / 179 | 10 / 427 | 23 / 121 | 7 / 9 |
| skew-4 | 6 / 54 | 10 / 57 | 29 / 43 | 7 / 11 |
| slit-28 | 8 / 105 | 10 / 65 | 22 / 467 | 9 / 29 |
| nearest_wall_ring | 9 / 26 | 21 / 30 | 13 / 20 | 8 / 26 |
| two_triangles | 96 / 1897 | 35 / 471 | 22 / 140 | 7 / 7 |

Entries are spans / integer ceiling on maximum volume κ₂. No witness is a
rule. The archived V2 JSONL matches all 502 generated jobs exactly after
JSON decoding; the corresponding 502 `sketch_layers_v2` inputs match too.

## Reproduction

Use a separate checkout at `d651e527` for the PoC, with its own target.
Set `POC` to that example executable and `OUT` to a new external location.

```sh
# in the PoC checkout
cargo build --profile iter --locked --offline --example section_relations
# in this checkout
cargo build --profile iter --locked --offline --example section_census
python3 scripts/experiments/section_census/build.py --adapter target/iter/examples/section_census --poc "$POC" "$OUT"
python3 scripts/experiments/section_census/measure.py "$OUT" > "$OUT.tsv"
sha256sum "$OUT.tsv"
```

Expected baseline: 2008 rows plus header,
`aea6ccec36feb91e67b1446d2f0ea0a236669468af44f068cfd4d96e3a6cc025`.
Subsequent routes can be named explicitly after `"$OUT"` in the last
Python command. Keep the P0 outputs and failures, not just the winners.
