# Two-level THB on the filleted pocket

[Protocol frozen at ac4b7eba](../pocket-thb-protocol.md) · [Basis contract](../../capabilities/local-thb-q2.md) · [Checks](thb.json) · [Section statistics](thb-section.json)

The five unchanged NURBS parents produce 13 initial conforming charts.
The coarse level has 832 cells. Ranking mapped centres around (4,4,6.3) mm
selects 628 of them at radius 4.547830 mm. This is a broad selection.
The ranking maximizes budget agreement, not the fraction of unknowns near
the corner. Only functions with their entire support inside this region
enter at the finer level. Removing their contributions from the coarse
basis leaves 1144 truncated or untouched coarse and 6240 fine scalar
functions. The clamp leaves 21744 free components, 0.77% below target.

All 6656 fine cells still serve integration. Automatic Gauss/Duffy uses
6720 integration subcells. The 57137 scalar nodal samples in the expanded
representation are dependent. The exported uniform analysis subdivision
describes evaluation, not the independent THB space. Interface restrictions
use shared trace coefficients. There is no physical C¹ promotion across
the 13 original charts, even where the uniform selective run allows it.

The Rust solve gives 0.002878976875 N·mm, −0.1463% relative to the
[locally refined FEM](local-fem.md) with 135,389 free displacement DOFs
on one symmetry quarter. Uniform C⁰ and selective C¹ gave
−0.1229% and −0.0405%. THB does not win on energy here. The trial spaces
are different and need not be nested. Domain marking, chart continuity
and local resolution all change. The FEM itself retains discretization
error. No pointwise conclusion follows at the sharp floor.

## Reproduce

Follow [the budget study](budget.md) and [the local FEM run](local-fem.md)
to prepare the unchanged inputs, comparison fields and Python environment.
Use a fresh output directory. The receiver writes checks.json and
section.json with absolute differences in MPa ordered by median, p95 and
maximum. The earlier uniform fields may be cached on the same grid.

```bash
cargo test --locked --release --lib mechanical_job::polynomial
cargo build --locked --release --example solve_polynomial_native
mkdir -p build/thb
sed 's/4096/8192/g' build/pocket-review/job.json >build/thb/job.json
target/release/examples/solve_polynomial_native build/pocket-review/feature.json build/thb/job.json build/thb/result.json --certified auto --subdivisions 8 --thb 4 4 6.3 21912
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1
build/fem-env/bin/python scripts/experiments/tutorial_pocket_mark.py build/pocket-review build/thb docs/rtd/tutorials/pocket-thb-region.png
build/fem-env/bin/python scripts/experiments/tutorial_pocket_thb.py build/pocket-review build/thb build/local-fem/055 docs/rtd/tutorials/pocket-thb.png
```

## Local versus full section

On 28,998 common near-pocket samples the median, 95th percentile and
largest absolute differences in MPa are 0.00557, 0.04951 and 0.93137
for THB versus 0.00738, 0.05868 and 1.13933 for uniform selective C¹.
On 134,998 full-section points the median and p95 instead rise from
0.00162 and 0.02792 to 0.00296 and 0.03177 MPa. See the
[marked cells](../../rtd/tutorials/pocket-thb-region.png) and
[signed maps](../../rtd/tutorials/pocket-thb.png).
The largest sampled displacement jump is 5.48e-20 mm or less.
All predeclared numerical checks passed, including the independent
polynomial identities and the affine traction tests.
