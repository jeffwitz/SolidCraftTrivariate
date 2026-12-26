# A strong displacement field for vertical columns

Kind · Capability (offline mechanics, lot A)

## Contract

The standalone Rust tool reads one native body at a time through the checked
i128 reader. Supply an audited, injective column assembly with a manifold
material boundary. Coincident physical nodes at a common height must denote
the same material point. This excludes cracks, contacts between separate
solids and point or edge hinges. Use millimetres and a positive target spacing.

* Parents have unit domains, positive weights, degree one through three in
  the plane and degree one in height. Every axial control row must be an
  upright affine extrusion with constant homogeneous planar controls.
* Only lateral interfaces are admitted, with full physical height overlap.
  Partial planar ranges and reversed planar coordinates are allowed.
  Refuse swapped axes, height reversal, embedded edges, an inconsistent
  orientation cycle, a missing cover or a nonpositive sampled determinant.
* Geometry stays immutable. Exact native validation checks stored incidences
  and coverage. The tool relies on the constructor for geometric validity
  and regularity. Sampled determinants diagnose a failure and cannot prove
  regularity. Singular analysis, general solids and host admission are open.

## Field and numerical checks

Subdivide each native span from its longest sampled planar polyline.
Use the maximum planar degree of the body with a floor of two. Work in
exact rationals through Bezier extraction, side subdivision, propagation
of interface marks, node identity and denominator selection. The first
side in stored traversal order supplies one denominator per elementary
interval. Reversing a side reverses the order of its weights and nodes.
A rational trace in this space reproduces both coordinates since the
source homogeneous polynomial has degree at most the field degree.

Start from nodal rational interpolation inside each cell. Lift the
difference between each shared trace and its interpolated interior trace
by the endpoint Lagrange function in the transverse coordinate. Corrections
vanish at both ends. Restricting to a side therefore recovers its shared
trace. Tensor with one Q2 grid over the union of physical column levels.
Only occupied slabs contribute degrees of freedom. This imposes strong
continuity without multipliers, penalties or a change to the solid.

Use binary64 for the field, quadrature and sparse Cholesky solve. The
subdivision count uses the prototype's dimensionless 1e-9 integer tie
break. Integrate with five Gauss points on each planar subinterval per
direction and four in height. Compare all trace coefficients at three
interior stations per segment. Check the partition of unity, coordinates
and physical gradients at quadrature points in both factors. Their tensor
product reproduces rigid motions and uniform strain. These are numerical
regressions. Refuse nonfinite results, errors above 1e-8, nonpositive
work, relative residual above 1e-8 or exceeded mesh and assembly budgets.

The single linear isotropic test uses E = 210000 MPa and Poisson ratio
0.3. Apply an isotropic elastic bed of amplitude 20000 near minimum x
and a downward volume force of amplitude one near maximum x. Both decay
as exp(−(distance / quarter width)²) from the respective extremum of the
planar nodes. Work is fᵀu. This case has no clamp or surface pressure.

## Reproduction

From the repository root with a release build and Python 3.10 or later
for the optional regression driver, run

```sh
tool=tools/column-elasticity
cargo test --release --locked --manifest-path "$tool/Cargo.toml"
cargo build --release --locked --manifest-path "$tool/Cargo.toml"
cargo build --release --locked --example layered_section
python3 "$tool/replay.py" "$tool/target/release/column-elasticity" \
    --builder target/release/examples/layered_section --use-wide-fixture
```

The seeded tests solve 50 stepped pairs in two translated, rotated and
scaled frames. Check volume and degree counts analytically and refuse
tilted columns, invalid spacing and incompatible heights. The public
driver uses 11 histories from tests/regressions at both 4 and 6 mm.
The two-flat disk is a disclosed native snapshot from the checked-width
experiment at `5b0b3e497`, generated from
`material_cells/24_two_flats_on_round_stock.export.json` with `--placed`.
Omit `--use-wide-fixture` to require a complete builder replay. The
ordinary i64 builder still refuses this disk. To test independent native
files, replace the builder arguments with `--bodies DIRECTORY`.

The reviewer supplied `column_field.py` in `CdC_calcul_pour_Astra.zip`.
For each stored body and spacing h, instantiate Model(body,h) and call
solve with the two functions from load_case(model.xy). The frozen text
table records spacing, stem, active scalar unknown count across all
components, work, volume, shared segments and changed denominators.
Require identical counts and relative errors at most 1e-8 in work and
volume. For a single solve run `column-elasticity 4 file.body.json`.
Output gives path, unknowns, work, volume, relative residual, shared
segments, changed denominators, maximum sampled jump and affine error.

This standalone package isolates the numerical dependencies from the
kernel and plugin. It uses faer 0.24.4 from crates.io under MIT for
binary64 symmetric positive definite systems. Cargo.lock records exact
dependency versions and checksums. Retain the MIT copyright and license
notice with any redistributed copies and review transitive notices before
distribution. The Python prototype remains an external regression oracle.
