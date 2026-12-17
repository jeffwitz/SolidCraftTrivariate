# Local strips on two intersecting cuts

[Protocol 02022861](mixed-local-strips-protocol.md) ·
[Implementation 2bff8a71](../capabilities/mixed-local-strips.md)

Use the direct sketch and extrusion plan. The derived strips follow only
whole station joins. Adding the perimeter round gives the second history.

| Input | Pieces | Polynomial cells of degree 1 / 2 / 3 | Retained | Strips | Reused |
|---|---:|---:|---:|---:|---:|
| Plain | 225 | 11 / 1 / 211 | 2 | 17 | 0 |
| Rounded | 449 | 29 / 3 / 331 | 86 | 27 | 3 |

The plain history has two triangular prisms. The round adds 84 rational
bands in the retained set. Adding the round reused 3 strips and built 24.
Repeated input reused every strip. Cold and reused controls, membership
and parameter windows agreed exactly. Planning, hashing and checking all
the original cells are still necessary in this implementation.

| Input | Absent / simple / double / triple interior knots | Raw local sites | Strip sites with retained cells | Compatible cubic net |
|---|---:|---:|---:|---:|
| Plain | 6 / 125 / 3 / 72 | 3608 | 1656 | 5116 |
| Rounded | 20 / 195 / 7 / 114 | 9880 | 6624 | 6535 |

These counts describe different representations. Raw means every
original cell contributes all its sites. Each strip contributes its
own controls without sharing across strips. The final column counts
distinct homogeneous controls on the separate, fully closed
[compatible construction](mixed-compatible-lines.md). The rounded
case **does not** beat that count. Its unchanged rational bands alone
contribute 4032 sites. The strip route preserves the original 24 partial
joins. Knot multiplicities count only stations internal to the new runs.
A simple knot on a cubic segment is C², while a simple knot on a linear
segment is C⁰. No global continuity percentage follows from this table.
These counts do not measure storage bytes, displacement DOFs or speed.

## Verification

Restoring through knot insertion and elevation reproduced every original
control. Independent de Boor evaluations at one third of every original
sweep interval agreed with direct cubic evaluation of the four corner
rails. Both together determine the transverse bilinear map. All 50
development and ten reserved generated pairs passed. Controls included
three transformed curved profiles, an unequal-speed quadratic, a crease
that must retain its knot, budget exhaustion and a nonpositive weight.

On each archived history the complete strip integration stream was
byte-identical to the ordinary partial stream. SHA-256 digests follow.

* Plain `7656f87234b019400467ff3812b0875f88f68cfda42d9d3bb7977783ef0b8577`
* Rounded `7be98e34d1b8690d89e377b97a0fbbacc49466c5d50d6930f11617cd111815a8`

In a separate driver check, the rounded local grid with both divider
cancellation and component separation returned identical summaries
apart from the route label. This checks the wiring of the [immersed
experiment](mixed-separated-field.md). It does not evaluate a displacement
field in the geometric spline space.

## Reproduction

    export PYTHONPATH=scripts:scripts/experiments:tests
    cargo test --release --locked --lib -- mixed::strips::
    cargo test --release --locked --test mixed_sweep -- local_strips:: --include-ignored --nocapture
    cargo build --release --locked --example mixed_moments
    python3 tests/references/compare_mixed_strips.py --kernel target/release/examples/mixed_moments

With the original typed history and job from the [experimental
driver](../capabilities/mixed-physical.md#run) and SymPy, the combined
path is

    python3 scripts/experiments/mixed_physical.py "$model" "$job" \
      --kernel target/release/examples/mixed_moments --route strips \
      --cancel-dividers --separate-supports --local --output separated.json

Use a fresh output path. The file is a summary. Use the fragment-aware
Python sampler for stress and displacement.

The manual's one-sided load illustration can be regenerated with
Matplotlib and the same Python path.

    python3 tests/references/plot_mixed_bars.py
