# Optional serial G+Smo elasticity adapter

## Input

The adapter consumes geometry.xml, the explicit native-parents boundary-map.json,
and resolved-job.json from common analysis preparation. The mechanical job is
solidcraft_mechanical_job_v1 in mm, MPa and N. Each exported patch must
represent a full tensor-product rational quadratic Bézier cell in three
dimensions. The caller must supply a geometrically valid body with a regular,
qualified analysis space. Every interface must cover both complete sides. In
particular, assigning a quadratic polynomial basis to a rational geometry
does not satisfy the input contract.

Patch ordinal is the integer XML geometry ID. The input explicitly assigns
each side either to the exterior or to one interface and specifies parameter
permutations and reversals. The native exporter checks rational trace
identity. After conversion to binary64 the external reader additionally
checks the nine matched control positions and weights up to homogeneous gauge
with a relative readback envelope of 1e-12. This is a numerical transfer
check, not the native geometric certificate.

The resolved sides identify the patch and side (u0 through w1), with a list
of constrained components for a support and vector_mpa for a load. Changing
a job requires regenerating its resolved selections. The engine takes Young's
modulus, Poisson's ratio and quadrature from the job. Homogeneous
component-wise supports and constant vector surface tractions are admitted.

## Assembly and output

gsElasticityAssembler independently assembles constrained and unconstrained
systems with the same isotropic material. G+Smo uses quA=0 and quB equal to
the job's Gauss points per direction. A sparse LDLT solves the constrained
system. A zero or numerically indeterminate pivot and a relative algebraic
residual above 1e-8 cause refusal. The full assembly evaluates support
reactions, force and moment resultants, compliance and energy. Only the
explicit --matrices diagnostic serializes the full matrix. Patch
displacements are xyz coefficient triples in SolidCraft's w-fast order.
They can be evaluated independently or passed to the common field exporter.

The tool refuses an incomplete side inventory, partial interfaces, differing
rational trace spaces and unsupported degrees or material parameters.
Validation without a solve is available through --validate. A result path
must be fresh. This adapter does not qualify singular maps, arbitrary native
features, high-continuity coupling, adaptive quadrature or performance.

## Build and reproduction

G+Smo and gsElasticity are optional external dependencies. The previously
pinned revisions and license review apply; the adapter redistributes neither
upstream sources nor binaries. See [the dependency report](../reviews/2026-12-09-gismo-s51-preflight/README.md).
The optional adapter also requires the jsoncpp development package.

```sh
export PKG_CONFIG_PATH="$GISMO_INSTALL/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export LD_LIBRARY_PATH="$GISMO_INSTALL/lib:${LD_LIBRARY_PATH:-}"
cmake -S tools/gismo -B "$BUILD" -DSCT_BUILD_MECHANICS=ON \
    -DGS_ELASTICITY_SOURCE_DIR="$GSELASTICITY_SOURCE" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD" --target gismo_elasticity -j1
OMP_NUM_THREADS=1 "$BUILD/gismo_elasticity" --bundle "$BUNDLE" --job "$JOB" --output "$RESULT"
python3 tools/gismo/check_elasticity_job.py "$BUILD/gismo_elasticity"
```

The seeded generator contains 50 two-parent solids with distinct dimensions,
translations, cyclic physical axis permutations, rational reparametrizations,
permuted/reversed interface coordinates, varying interface weight gauges,
material parameters and positive/negative tractions. An exact uniaxial
extension solution supplies energy and every local displacement coefficient.
The declared relative envelopes are 1e-8 for energy and coefficients. A
partial interface, a missing exterior side and a mismatched rational trace
are separate refusal cases.
