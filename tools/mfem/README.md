# Serial MFEM solver on a native rational Q2 analysis view

Build with `tools/mfem/build.sh`. This checks out external MFEM v4.9
(d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec, BSD-3-Clause). By default
the checkout, the serial CPU build, and the optional driver are located in
`~/.cache/solidcraft-trivariate/mfem`. The standard Rust and WASM builds do
not use MFEM. The Python runner requires Python 3; comparison and generated
qualification additionally use NumPy.

For an already prepared common bundle (the semantic resolver produced the side
ordinals in `resolved-job.json`), run from this checkout:

```sh
python3 tools/mfem/common_job.py \
    --native-body "$bundle/analysis-body.json" \
    --geometry-map "$bundle/geometry-map.json" \
    --job "$bundle/job.json" --resolved-job "$bundle/resolved-job.json" \
    --solver "$HOME/.cache/solidcraft-trivariate/mfem/driver/solve_nurbs" \
    --output-dir "$HOME/solidcraft-artifacts/mfem/solution"
```

For the historical FieldCraft h0 analysis bundle, supply
`--manifest "$bundle/source-manifest.json"` in place of the two geometry
arguments. Both sources describe a rational triquadratic Bézier cell for
each analysis patch. On the recent CAD path, the geometric preparation
derives those cells from the actual native history. Use the resulting
`analysis-body.json` for the mechanical space and retain the original
persistent body separately.

The solver reads an MFEM NURBS mesh, uses its existing vector geometry finite
element space and MFEM's ElasticityIntegrator, integrates prescribed vector
tractions and eliminates specified displacement components. Its serial
Gauss–Seidel-preconditioned CG solve uses a relative tolerance of 1e-13.
The runner checks that six independent rigid motions are constrained on
every connected component. Each quadrature rule is checked for its actual
number of points before assembly.

`result.json` includes the energy (N mm), force and moment resultants,
compliance, relative free residual, coefficients in native w-fast order,
and physical map, derivative, displacement and stress samples at three
interior parametric points per patch. The trace maps, DOFs and knot layouts
are generated before assembly by reading the exact homogeneous control data.
The volume integral and minimum sampled determinant are evaluated at Gauss
points. A positive sampled determinant is a diagnostic only; geometric
validity must be established upstream.

The exporter admits positive-weight Q2 cells with complete Q2 side pairing.
Every edge incident to more than one patch obtains its topological identity
from shared trace DOFs. A change of homogeneous gauge must be constant over
each interface and consistent around every cycle. Partial-side input,
non-Q2 geometry, missing sides, conflicting gauges and incompatible node
identification are explicit refusals.

See the [acceptance criteria](../../docs/reviews/mfem-native-q2/qualification.md).

For a separate polynomial Q2 field on a regular higher-degree, multispan
native NURBS geometry use [the independent-field profile](../../docs/capabilities/mfem-independent-field.md).
