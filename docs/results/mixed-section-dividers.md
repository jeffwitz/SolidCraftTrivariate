# Do artificial dividers affect immersed quadrature work?

[Protocol](mixed-section-dividers-protocol.md) 5f5f3bb6 ·
[Implementation](../capabilities/mixed-section-dividers.md) 121c9487 ·
[Scalar record](mixed-section-dividers.json).

All station and invariance gates passed. The history, 449 original pieces
and 24 partial interfaces on the rounded model are intact. The optional
integration view visits **200 swept and 4 angular regions** instead of
365 and 84. On the plain model 225 swept regions become 153.

| Case | Free vector components | Full leaves before → after | Stations before → after | Relative stress difference |
|---|---:|---:|---:|---:|
| Plain, uniform | 1,617 | 128 → 168 of 270 | 6,509 → 4,462 | 6.86e-15 |
| Plain, local THB | 4,914 | 698 → 811 of 1,320 | 14,237 → 9,775 | 8.20e-15 |
| Rounded, uniform | 1,617 | 70 → 119 of 270 | 12,305 → 5,704 | 1.45e-14 |
| Rounded, local THB | 4,914 | 518 → 666 of 1,320 | 26,473 → 12,374 | 1.74e-14 |

The last column rounds up the relative Euclidean difference of the
stress tensors at 277 or 521 points from the direct net. Maximum
discrepancy over the 125 moments is below 1.59e-15 leaf volumes against
the original cover and 1.75e-15 with the shortcut disabled. Original and
compact runs give the same support decisions, extension pattern and
free count. The rounded local energies are 1.489501854705887 and
1.489501854705881 N mm. These checks isolate the integration change.
The local THB band is prescribed. Peak resolution remains untested.

## Costs observed in this run

| Rounded | Read and integrate (s) | Through solve (s) | Peak RSS (MiB) |
|---|---:|---:|---:|
| Uniform, original | 0.327 | 0.613 | 123.4 |
| Uniform, compact | 0.247 | 0.638 | 123.8 |
| Local, original | 0.564 | 2.896 | 287.7 |
| Local, compact | 0.385 | 2.585 | 287.4 |

One observation per arm in a separate process, original first. Times
include reading the same private section stream, choosing the cover,
computing moments and loading. The second column of times includes
assembly and solution. The common native replay and stream generation
took another 1.406 s on the rounded part. The uniform total rose even
though the station count fell. These data do not establish a general
speedup. The compact path remains opt-in.

## Controls and reproduction

All 50 development and ten separately seeded held-out boxes passed with
maximum error below 1.67e-15 leaf volumes against analytic Cartesian
powers. Cases include a five-piece tiling with no initial complete
shared side. A true gap of 1/1000 of the box width remains present.
Two rails separated by 1/10¹⁸ remain distinct under exact grouping.
That last test concerns coefficient identity alone, not the numerical
resolution of such a gap. Different region tags remain separate.

From the root with the [usual environment](../capabilities/mixed-physical.md#run)
and Linux peak RSS convention, run at 121c9487 with the same Rust sources.

    export PYTHONPATH=scripts:scripts/experiments:tests
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    cargo build --release --locked --example mixed_moments
    python3 -m unittest discover -s tests -p test_mixed_cover.py
    python3 -c 'from test_mixed_cover import family,verify; print(max(map(verify,family(0xa1d3f72c,10))))'
    python3 tests/references/compare_mixed_cover.py --kernel target/release/examples/mixed_moments

The comparison reads the archived job and typed operations. It drops the
cached body and replays the plain prefix separately. Child processes
receive the unmodified section stream. Worker timings exclude imports
and comparison probes. No model or stiffness dumps are required.
