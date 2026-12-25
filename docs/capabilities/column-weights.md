# Capability · Common weights on internal column cuts

`columns::aligned_layered_section` is a separate opt-in construction on
exact [material columns](planar-overlay.md). The default, stored history,
locked replay, bounded mode and solver keep their existing policies.

## Construction and limits

Before choosing charts, reduce each oriented homogeneous side to its
primitive polynomial net. A side with fixed rational clock and no free
affine multiplier prescribes the ratio of its last and first weights.
Propagate these ratios in the section graph. Reject a contradictory
product around a cycle, nonpositive weights and unresolved maps.

Each connected component retains one constant scale. Compare normalizing
the minimum, maximum or midpoint of the two extrema to unity. Choose by
the certified planar distortion within the proposed layout before P1.
Apply only a constant to the fixed sides. On an affine segment multiply
the homogeneous linear polynomial by the positive linear interpolation
of the endpoint weights. This leaves every parameter value in place
and raises degree at most to two. Use the same rule for new spokes and
propagate the exact midpoint weight through a fan. No additional gauge
factor is needed at a closed chart corner.

The boundary maps and clocks are preserved. Coons interiors and the
winning charts can change. Run the existing orientation, coverage,
regularity, height-dependent P1, storage and native interface checks.
There is no tolerance for denominator equality. No rescue after a failed
P1. Do not select this mode based on the analysis job.

Different columns have independent scales. In particular a closed cycle
through several columns may have nonunit weight product in the original
source clocks. Internal agreement does not imply proportional denominators
between columns, nested knot grids or solver admission. Keep the existing
strong trace method available. No weak coupling added.

## Checks

```sh
cargo test --profile iter --offline --locked --test transverse_contours
cargo build --profile iter --offline --locked --example layered_section
python3 scripts/check_transverse_contours.py target/iter/examples/layered_section /tmp/sct-aligned-check --aligned
python3 scripts/experiments/native_traces/weights.py target/iter/examples/layered_section /tmp/sct-crossing-check /tmp/sct-weight-check
```

Use the public [transverse replay](transverse-contours.md) as input to the
diagnostic. Compare original and aligned on the same accepted histories.
The diagnostic requires the quadratic two-height domain of the original
trace study. It does not perform a solve. The Rust test reconstructs each
denominator independently from the native controls and requires proportional
values on every common span of every internal interface. Degree plus one
distinct rational values determine the polynomial identity. Use the same
seeded 50 histories and independent segment volumes as the ordinary path.
