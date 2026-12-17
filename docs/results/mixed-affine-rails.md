# Straight source geometry and physical integration

[Protocol](mixed-affine-rails-protocol.md) 15abbdbb ·
[Direct construction](../capabilities/direct-uspline.md) 319eb217 ·
[Measurements](mixed-affine-rails.json).

The [previous ideal-volume discrepancy](mixed-physical.md) was already
present **before** quadrature. Rounding each ordinate handle independently
can move it off a straight line. With a shared cubic sweep coordinate,
the affine ordinate is available exactly at every control. The direct
builder uses it when the whole source polygon, endpoint pins and projection
permit it. The bounded curved-rail fit and all material checks remain.

## Results at 319eb217

Each pair contains the bare cuts and the same cuts with a perimeter round.
A symbolic pass requires both the constant and the pi coefficients of the
volume to equal the analytical values separately. The next column compares
the numerical integral to the ideal volume in binary64. The final column
compares **all** 125 moments between the three representations, per leaf,
divided by that leaf's volume. Maxima are rounded up across both grids.

| Straight-sided histories | Earlier misses | Symbolic passes | Relative ideal volume error | Maximum moment difference |
|---|---:|---:|---:|---:|
| Initial development | 66 | 100/100 | 3.07e-16 | 2.69e-15 |
| Previously reserved | 14 | 20/20 | 4.41e-16 | 2.69e-15 |
| Newly reserved | unseen | 20/20 | 2.92e-16 | 2.69e-15 |

The two original curved histories reproduced the previous numerical
records exactly. Both circular orientations still differ by about 2.80e-7
in relative volume from their ideal circular geometry. The straight-line
proof does not apply to them. Changing the geometric certificate did not
require changing the physical field, support extension or quadrature.

The first new rounded specimen uses 38 pieces with 20 partial joins.
Both closures use 50 working elements. At equal resolution all three
routes select identical active sites and extension patterns.

| Grid | Free vector components | Strain energy (N mm) | Relative stress difference at 48 probes |
|---|---:|---:|---:|
| Uniform | 3,630 | 0.423263506336 | <4.62e-15 |
| Local THB | 11,424 | 0.442792895182 | <6.42e-15 |

Stress differences compare the tensor vectors at common physical points
with the first extracted net. The difference in energy between grids shows
why this test of partition independence cannot certify peak stress.

## Curved control case

![Two sections of the same rounded model](../rtd/_static/atlas/mixed-sections.png)

The orange lines in the upper middle view extend subdivisions into a
neighbouring region. The partial integration route omits them. At X = 0
both voids appear and the two section partitions coincide. Each dark
green square has a three-dimensional inclusion proof. A leaf can look
filled in one slice without being proved full through its thickness.

## Reproduction

Use the [solver instructions](../capabilities/mixed-physical.md) to
prepare the history and example executable. Run with NumPy and SciPy,
and use Matplotlib for the figure. The order below keeps the two
ten-pair series separate in the logs.

    export PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1
    cargo test --release --locked --lib affine_tests
    cargo test --release --locked --test mixed_sweep -- --include-ignored --skip moments::
    python3 tests/references/mixed_moments.py --kernel target/release/examples/mixed_moments
    cargo test --release --locked --test mixed_sweep -- moments:: --include-ignored --nocapture --skip moments::fresh_lines --test-threads=1
    cargo test --release --locked --test mixed_sweep -- moments::fresh_lines --include-ignored --nocapture
    python3 tests/references/plot_mixed_sections.py build/mixed/feature.json target/release/examples/mixed_moments build/mixed/sections.png

Each JSON entry stores the relative ideal volume error and maximum
normalized moment difference. Both rounded mechanical controls include
their full scalar comparisons. The fresh run uses the reserved transform
with a new seed, so its console prefix is also "reserved". The saved
records distinguish it with the key "fresh".
