# P3: whole-wall cuts, one L1 closure

**Capability / development evidence, 23 December 2026.** Opt-in polygonal
slice, kernel and adapter `e5fa42a8`, [contract](../../capabilities/section-bridges.md).
No defaults changed. **Not eligible for migration.** The same two exposed
three-opening sections remain lost against P1. A separate, stricter motion
diagnostic is red. Do not waive D8, certification or a storage refusal to
raise a score. No reserved inputs, timing claim, solver admission or release
qualification. No curved bridge, edit or multi-depth support here.

## Exposed inputs

The P0 input digest covers 500 development sections plus two witnesses.
Use the same 500 for every row, at actual recipe height; do not count
`plate` and `offset` toward percentages. Both P2 and P3 enforce corner
capacity before and after the allowed P1 refinement; P1 alone does not.

| Stage | A | B | C | No plan | A + B |
|---|---:|---:|---:|---:|---:|
| [P1](../2026-12-23-section-refinement/README.md) `9d53c06a` | 307 | 118 | 62 | 13 | 425 |
| [P2](../2026-12-23-section-search/README.md) `0ce18e09` | 338 | 130 | 15 | 17 | 468 |
| P3 `e5fa42a8` | 413 | 82 | 3 | 2 | 495 |

| P3 family | A | B | C | No plan |
|---|---:|---:|---:|---:|
| cluster | 24 | 21 | 3 | 2 |
| grid | 50 | 0 | 0 | 0 |
| margin | 34 | 16 | 0 | 0 |
| notch | 50 | 0 | 0 | 0 |
| occluded | 33 | 17 | 0 | 0 |
| row | 50 | 0 | 0 | 0 |
| skew | 40 | 10 | 0 | 0 |
| slit | 32 | 18 | 0 | 0 |
| symmetry | 50 | 0 | 0 | 0 |
| unequal | 50 | 0 | 0 | 0 |

* P3 retains all 483 P2 successes and adds 15. On those **same 483**, spans
  fall from 9,576 to 5,774 (311 fewer, 172 unchanged, none more); parents
  from 5,190 to 4,932 (162 fewer, 243 unchanged, **78 more**). A parent is
  not a span, a temporary restriction or a mechanical degree of freedom.
* Compared with P1: 13 recovered, [two lost](../../blockers/2026-12-23-guarded-spokes.md).
  On 485 common successes, 482 fewer spans and one tie; `skew-22` and
  `skew-33` grow from 10 to 40 and 19 while leaving C for B and A. No P1
  A/B **retained** result receives more spans or falls to C. The two lost
  inputs were A and B. These are regressions, not invalid drawings.
* 498 successes: 5,058 parents and 5,900 spans. 475 unrefined, 22 refined
  up to factor four and one over four within sixteen. The three warnings
  are `cluster-9`, `cluster-39` (angle), `cluster-45` (cost). 428 raw angular
  ceilings at most ten. Strict A first would yield 456/39/3; the approved
  A/B order changes 43 choices and saves 418 spans.
* Winners: 326 Bridge, 122 Chord, 49 Slide and one Original. Median 36 trials
  among successes. 300 winners report a slide budget stop; both misses also
  report a budget stop. A verified body is not an optimality certificate.
* The independent separating-axis Cartesian product matches all 502 authored
  wall inventories as **sets**: 1,545 singletons, 1,276 doubles, 613 triples,
  50 quadruples over the 500, at most 47 sets per input. The first pilot
  truncated some small graphs at 24. Removing that limit and allowing shared
  spoke endpoints did not fix the last two misses. Only the finite wall set
  class is exhausted, not every spoke placement. The five-hole test selects
  a single link, and the six-hole test exercises explicit truncation.

## Witnesses and checks

`plate` has seven parents, seven spans, eight interfaces and κ₂ ≤ 7 (A).
`offset` takes `cut0-e1` and `cut1-e2`, not the closest pair, eight parents
and eight spans, κ₂ ≤ 26 (B). Physical identities are verified across the
bridge, not inferred from counts. `slit-28` goes from 352 spans (eight
parents) to 20 (eight) to nine (nine). It trades angular ceiling 4 for 16
between P2 and P3 at the same volume ceiling 29. `cluster-49` needs eleven
spans in P3 instead of the P1 minimum of 1,064 for that original plan.

At `e5fa42a8` the original comparison adapter and the clean rebuild matched
byte for byte. The independent census reads real controls, checks the
oriented boundary, exact area and moments, restrictions, names, map bounds
and 8,727 wall pieces on the 500 successful bodies, including both witnesses.
2,000 wall metadata corruptions in copies were detected. Both STEP presentations
of all 500 bodies pass OCCT volume and centroid checks; maximum absolute
volume deviations are 2.33e-10 mm³ (design) and 4.66e-10 mm³ (conforming).
That is 1,000 reads, not 1,000 separate inputs. No substituted B-rep.

P2 `cluster-48` still fails **conforming** export. Independent rational
propagation on its saved 23 parents / 86 spans finds 214 temporary boxes.
Two boxes of `patch12_layer0` require a primitive homogeneous coefficient
of 25,539,575,671,312,218,720, larger than signed 64-bit storage. P3's
eleven single-span parents avoid this case, not a fix to the exporter.

## Transformation: preserve the failed diagnostic

On the 502 comparisons with `(x,y,z) → (3x − 4y − 71, 4x + 3y + 29, 5z)`,
all 500 selected initial **and** final bodies agree under the exact similarity,
including a single projective multiplier per parent and identical metadata,
interfaces and labels. Same two refusals. Grades, numbers of parents and
spans, winner, strict grade, bounds and completion agree on every success.

**Strict audit exits 1**: 490 successes with identical diagnostics, ten with
fewer admitted alternatives, two identical refusals. The sole changed field
in the adapter is `accepted`. Per-trial comparison of `Selected.trials`
identifies eleven `Map(Storage(CoefficientOverflow))` results on transformed
alternatives that were previously admissible but not selected:

| Exposed case(s) | Lost proposal(s) |
|---|---|
| `cluster-7` | Slide 1 and 3 |
| `margin-25`, `margin-29`, `margin-43` | Original 22 |
| `margin-9`, `margin-10`, `margin-13`, `margin-14`, `margin-33`, `margin-38` | Original 23 |

These are native proposal storage failures, not STEP failures or a change
of angular bounds. They are distinct from the P2 temporary view overflow.
Do not infer that the winner is always invariant outside this exposed set.
Keep the counterexamples before pursuing a wider exact representation.
The offline motion audit checks both nets even on a diagnostic mismatch;
run it again without `--adapter` to recheck the two saved directories.

## Focused regression record

`e5fa42a8`: formatting and the production generality ratchet passed; seven
Python tests, 24 active Rust integration tests (10 regular, five bridges,
five tensor refinement, four search) and six corner-support unit tests passed.
The ignored regular-section cohort is intentionally not a new draw. The
seeded fifty pairs and their copies are active tests. With the follow-up motion tampering test, all eight offline Python
checks pass; the Rust sources and census adapter are unchanged. The strict result above remains red. No manual T3 on this stack.

## Reproduction

Use the P1 outputs `P1`, a private Cargo target, a new directory `D` and the
station OCCT reader `STATION_OCCT`. The frozen-input reader checks the digest.

```sh
export STATION_OUT="$D/readback"
mkdir -p "$STATION_OUT"
P=scripts/experiments/section_census
T="$CARGO_TARGET_DIR/iter"
cargo test --profile iter --locked --offline --no-fail-fast --test section_bridges \
  --test section_search --test section_refinement --test regular_sections
cargo test --profile iter --locked --offline --lib sketch_corner_supports
python3 -B -m unittest discover -s tests -p test_section_census.py
cargo build --profile iter --locked --offline --example section_census
A="$T/examples/section_census"
python3 -B "$P/bridge_oracle.py" "$A"
python3 -B "$P/search.py" "$P1" "$D/outputs" --adapter "$A" --route P3
rustc --edition 2021 "$P/export.rs" --extern solidcraft_trivariate="$(ls -t "$T"/deps/libsolidcraft_trivariate-*.rlib | head -1)" -L dependency="$T/deps" -o "$D/export"
for view in design conforming; do
  python3 -B "$P/check_step.py" "$D/outputs" "$D/$view" --all --view "$view" --export "$D/export" --reader "$STATION_OCCT"
done
# This deliberately reports a nonzero result for *any* diagnostic difference.
python3 -B "$P/motion_audit.py" "$D/outputs" "$D/moved" --adapter "$A"
```
