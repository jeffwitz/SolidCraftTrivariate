# P2 development diagnostic

[Scope and policy](../../capabilities/section-search.md). Capability, not
qualification. Compare against P1 `9d53c06a` on the same exposed P0 jobs.
Keep both extra witnesses out of the 500. No historical or reserved change.

## Reproduction

Use a private `CARGO_TARGET_DIR`, a new scratch directory `D`, previously
recorded P1 outputs `P1` and the station OCCT reader `STATION_OCCT`.

```sh
export STATION_OUT="$D/readback"
mkdir -p "$STATION_OUT"
cargo test --locked --offline --profile iter --no-fail-fast \
  --test section_search --test section_refinement --test regular_sections
python3 -B -m unittest discover -s tests -p test_section_census.py
cargo build --locked --offline --profile iter --example section_census
P=scripts/experiments/section_census
T="$CARGO_TARGET_DIR/iter"
python3 -B "$P/search.py" "$P1" "$D/outputs" --adapter "$T/examples/section_census"
rustc --edition 2021 "$P/export.rs" --extern solidcraft_trivariate="$(ls -t "$T"/deps/libsolidcraft_trivariate-*.rlib | head -1)" -L dependency="$T/deps" -o "$D/export"
python3 -B "$P/check_step.py" "$D/outputs" "$D/step" --export "$D/export" --reader "$STATION_OCCT"
```

The first mobile pilot still missed 53 inputs. Retain the protected rays,
check the full dyadic support lattice and try displacements of the entire
row as well as neighboring splits. A failed initial assertion on `notch-11`
compared the winning upper bound to that of a more expensive static layout.
Both reach 7, but with 11 versus 12 spans. The regression checks **both**
full best scores: static 11/9/9/6, mobile 11/9/7/7 in span, parent, volume
and angle order. No change to production selection for that assertion.

Do not infer supported edge operations, performance, host replay, solver
admissibility or default eligibility from an offline diagnostic. In particular
report P1 regressions even though P1 did not require a support-capacity check.

## Results at `0ce18e09`

All 19 active integration tests, 6 D8 unit tests and 6 census tests pass
including the six previous separation failures, the seeded 50 notches and
invariance checks. The rebuilt adapter matched the pilot binary byte for byte.
The 500 exposed inputs, excluding `plate` and `offset`:

| Family | A | B | C | No plan |
|---|---:|---:|---:|---:|
| cluster | 19 | 19 | 8 | 4 |
| grid | 37 | 13 | 0 | 0 |
| margin | 18 | 16 | 7 | 9 |
| notch | 50 | 0 | 0 | 0 |
| occluded | 33 | 17 | 0 | 0 |
| row | 50 | 0 | 0 | 0 |
| skew | 27 | 23 | 0 | 0 |
| slit | 23 | 27 | 0 | 0 |
| symmetry | 50 | 0 | 0 | 0 |
| unequal | 31 | 15 | 0 | 4 |
| Total | 338 | 130 | 15 | 17 |

483 successes (5,190 parents, 9,576 spans, 66 refined bodies). 232 slide,
214 material chord and 37 original proposals win. 285 winners hit the
slide budget; median trials among successes: 32. 395 have angular ceiling
at most 10. Strict A before B would choose 416/52/15. Joining A and B
changes 78 choices and saves 698 spans, not a mechanical comparison.
`plate` is A with 8 parents and 20 spans. `offset` is B with 8 and 13.

Every winner passed exact independent body and source checks, including
9,551 labeled wall pieces with the two witnesses; four tamperings per
body (operation, interval, duplication, edge) were detected in all 1,940
attempts. Against the 487 unguarded P1 successes, 12 gains but **16 losses**,
5 increases in span count and 3 demotions to C among former A/B cases.
All 17 misses include a reserve rejection; this need not be the only cause.
No automatic eligibility. This checkpoint adds 672 net production lines;
retirement and net code reduction remain open.

### Exchange failure retained

The small conforming STEP check stopped on `cluster-48`: the propagated
restriction in `nurbs_body::views::restrict_view` cannot be encoded as an
integer cell (`temporary cell coefficient encoding: rational homogeneous net
exceeds i64`). The body itself reopens and passes the restriction checks.
Both native presentations were subsequently checked independently on **all**
485 built bodies, including the witnesses. The conforming route passed 484,
with the same failure only. The design-face route passed 485. Largest
absolute volume differences among successful OCCT reads: 5.83e-10 and
2.33e-10 cubic mm respectively. The second presentation is not a fallback
or a repair. Keep the failing check red until corrected independently.
The offline driver now permits both follow-ups (new folders, separate exits):

```sh
python3 -B "$P/check_step.py" "$D/outputs" "$D/all-conforming" --all --view conforming --export "$D/export" --reader "$STATION_OCCT"
python3 -B "$P/check_step.py" "$D/outputs" "$D/all-design" --all --view design --export "$D/export" --reader "$STATION_OCCT"
```
