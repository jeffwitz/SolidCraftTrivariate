# Three-engine reception of the native opening chamfer

The model and external solutions come from the [preceding reception](../native-chamfer-gismo/).
The witness is a replayed extrusion, through cut and opening chamfer. Its four original
NURBS parents have degrees (4,2,1) and (2,4,1). The Rust adapter integrates on eight
extracted spans, couples a polynomial Q2 displacement at complete interfaces and
applies a three-component top traction with the bottom fully clamped. It uses
the original rational map and its derivatives at every volume and face quadrature point.

The comparison uses the 27 cell-local Lagrange values of each component. Coordinates
are in mm. It also checks the MFEM displacement and stress at three interior points
per span. For G+Smo the comparison evaluates its Bernstein coefficients on the same
Lagrange grid. It matches cells through parent identity and native parameter intervals.
The q24 VTU contains the Rust displacement and stress fields, including cell-local
values on both sides of each material interface.

## Observed results

All three solvers used 120 scalar coefficients and 360 vector coefficients,
including 288 free DOFs.

| Points per direction | Rust energy (N·mm) | G+Smo energy (N·mm) | MFEM energy (N·mm) | Rust relative residual |
|---|---:|---:|---:|---:|
| 16 | 0.04087694114040564 | 0.04087694114040664 | 0.04087694114040158 | 8.44e-13 |
| 24 | 0.04087694114007767 | 0.04087694114008862 | 0.04087694114008318 | 8.30e-13 |

At q24, the maximum absolute difference in the local displacement nodes is
3.99e-16 mm against G+Smo and 2.62e-16 mm against MFEM. The largest
absolute component difference against the 24 MFEM interior stress samples
is 6.21e-12 MPa in Mandel notation. Applied resultants are
(61.633490517, −105.657412315, 422.629649259) N. The difference in
reaction components against MFEM is at most 5.48e-11 N at q24.

The Q2 nodal interpolation of the native coordinate map differs from the
true map by up to 0.42048 mm on the 24 interior sample points. This is a
counterexample to physical affine completeness of this displacement field
on the chamfer. The constant-translation modes are present, as follows
from the Q2 partition of unity. This reception does not establish exact
moment balance on the rational quartic geometry.

The Rust source revision is `8656927a2717e053ed952326fbb85f7a7649d3d6`.
The analytical regression tested 50 joined prism pairs with multiple spans,
degree 3 or 4 geometry, varying sizes, axis permutations, translations,
interface orientations and material/loading parameters. Each reproduced the
uniaxial traction energy and support resultant to the prescribed relative
1e-8 tolerance. The admission tests rejected a mismatched trace partition,
a partial interface, a partially selected exterior side and a missing clamp.

## Reproduction

Run from the root of the integration checkout. The Python field checks use NumPy,
SciPy and VTK. The reference archive includes the native history, body, material
and boundary definitions and the independent q24 solutions. The supplemental archive
contains the q16 references and job files, Rust results and visualization.

```sh
cargo build --locked --offline --profile iter --example solve_polynomial_native
cargo test --locked --offline --profile iter --lib mechanical_job::polynomial::tests
cargo test --locked --offline --profile iter --test bezier --test cubic_traces
repo=$(pwd)
solver=$(realpath "${CARGO_TARGET_DIR:-target}/iter/examples/solve_polynomial_native")
mkdir -p "$HOME/solidcraft-artifacts/reproduce-rust-chamfer"
cd "$HOME/solidcraft-artifacts/reproduce-rust-chamfer"
unzip "$repo/docs/reviews/native-chamfer-gismo/chamfer-reception.zip"
unzip "$repo/docs/reviews/rust-native-chamfer/rust-reception.zip"
for q in 16 24; do
    "$solver" feature.json "job-q$q.json" "reproduced-q$q.json"
    python3 "$repo/docs/reviews/rust-native-chamfer/compare.py" "reproduced-q$q.json"
done
```
