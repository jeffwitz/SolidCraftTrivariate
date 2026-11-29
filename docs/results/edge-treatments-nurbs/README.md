# Planar offset foundation — development checkpoint

Date: 2026-11-29. Base: `f2d3836` (plan), implementation parent `cea5fd6`.

Environment: Linux x86_64, rustc 1.99.1 (58cf8f9c3 2026-10-13), Python 3.12.3.

This checkpoint is not completion of phase 1 and does not enable plugin edits.

## Measured scope

The frozen seed-271828 corpus has 55 curves: 51 Pythagorean lines, one rational
circle arc, one PH curve, and two general rational curves. Native output gives
53 exact offsets and two `NormalLengthNotPolynomialSquare` refusals. The
independent Fraction oracle compares each accepted curve at seven rational
stations; all 371 comparisons pass. This diagnostic complements the native
whole-span polynomial identity, and is not an independent whole-span proof.

The checker rejects malformed result schemas, duplicate/missing result IDs,
wrong exact/refused outcomes and incorrect exact controls. A schema mismatch
was found during integration, corrected, and the native comparison rerun;
the earlier empty comparison is not counted as evidence.

## Reproduction

Run from the repository root (Python requires mpmath):

```sh
cargo test --lib edge_ops::offset
python3 -m unittest discover -s tests/references -p test_edge_offset_oracle.py
python3 tests/references/run_edge_offset_native.py --output build/offset-native-results.json
python3 tests/references/edge_offset_oracle.py --results build/offset-native-results.json --output build/offset-oracle-report.json
python3 scripts/check_edge_generality.py --base-ref f2d3836
```

## Limits

No general approximate offset, curvature/local-size or global-interference
certificate is delivered here. Exact offsets may still self-intersect or
become singular. Degree and integer-storage budgets can cause typed refusals.
Positive Bernstein controls are sufficient, not necessary, for positivity;
subdivision to resolve inconclusive positivity is not implemented yet.
Quantization, Möbius/subdivision invariance campaigns, vertex junctions, volume
construction, recipe replay and plugin dispatch remain pending.

The phase-0 plan requires owner review before volume construction. Existing
live bracket paths remain frozen demonstrators. No full `make check`, desktop
campaign or CI was run for this development checkpoint.
