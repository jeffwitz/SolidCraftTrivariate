# Rust polynomial Q2 displacement on native NURBS geometry

Kind: Capability.

The independent field mode consumes a replayable native feature and a
solidcraft_mechanical_job_v1 displacement job. The native definition must
reproduce the cached NURBS body and pass structural validation plus the
strict Bernstein Jacobian certificate on every closed span. Native
coefficient storage and exact extraction limits apply. An inconclusive
certificate refuses the job.

Each extracted native span uses its original rational tensor geometry.
The field has 27 polynomial triquadratic Lagrange functions with nodes
at the endpoints and midpoint per coordinate. Physical gradients use the
inverse Jacobian of the original map. The elasticity matrix is assembled
by extracted_space::assemble_sampled and solved by the existing constrained
elasticity solver. Inputs and parent controls are immutable. Old rational
Q2 jobs continue to use their existing solver and approximation.

## Coupling and boundary conditions

Adjacent spans of a parent share the trace's nine nodal coefficients. Each
native interface must join two entire parent sides. After applying its exact
affine parameter rescaling, transposition and reversals, the distinct tangent
span breaks must match. Exact parameter node sets verify this requirement.
Displacements couple by certified incidence. Geometric proximity plays no
role in the numbering. Native surface weights enter the geometry evaluation;
the displacement basis has unit weights.

Semantic job selections must resolve to complete exterior sides. The job
may prescribe homogeneous components and constant vector tractions. Each
material component requires at least one fully clamped face. This regular
mode supports an empty refinement-step list within the job's cell budget.
The rational map is converted to binary64 for integration. The algebraic
solver targets a reduced relative residual of 1e-12.

On a curved rational map the space does not generally contain all physical
affine displacements. Translation is captured by partition of unity.
Physical rotations and exact moment balance require separate verification.
The solver returns support reaction forces, the applied resultant, and
the cell-local nodal fields in original parent coordinates. Reactions are
computed on the constrained components from the original full system.

[Reception, field comparisons and commands](../reviews/rust-native-chamfer/README.md)

## Certified boundary-rail profile

`--engine rust --field certified-polynomial-q2-c0` replays the native feature
and checks its cached body, material interfaces and geometry. Cell-local
polynomial Q2 displacements have bounded parametric gradients. On an admitted
rail the homogeneous determinant numerator is comparable to the sum of the
two inward transverse distances. Positive rational weights bound the
denominator above and away from zero. The cofactors stay bounded, so the
stiffness density is bounded by an integrable multiple of 1/(s+t). This
argument applies to every local basis function. Numerical stresses are
reported only at interior evaluation points.

The Rust implementation uses tensor Gauss on regular cells and transverse
Duffy triangles on cells incident to certified parallel rails. Each supplied
weight includes the integration-coordinate transformation. The physical map
supplies the remaining volume factor. Integration subdivisions preserve C0
coefficient counts and native parents. The job's requested order is the
one-dimensional Gauss point count. `--quadrature tensor` forces the tensor
rule for diagnostics while retaining geometric certification.

Constant physical tractions use a separate two-dimensional surface integral
with the norm of the tangent cross product. Homogeneous displacement supports
constrain the trace coefficients directly. The force resultant and individual
nodal loads are checked against the independent assembly in the reception.
Unsupported or inconclusive singularities refuse the solve.

## Uniform h refinement of the certified Q2 C0 field

The certified Rust profile accepts `--h-level N` through
`scripts/solve_native.py` and the `solve_polynomial_native` executable. At each
level it bisects every current conforming analysis cell in three parametric
directions. The kernel restricts each homogeneous Bézier net exactly on the
child box using arbitrary-precision rational arithmetic. The solver converts
these controls to floating point when evaluating the restricted map.
The independently numbered polynomial Q2 trace coefficients give C0
continuity. Each child inherits the parent's positive-Jacobian certificate
and precisely the certified singular rails incident on its boundary.
Parent IDs, controls, interfaces, design faces and saved history remain
unchanged.

Each level produces eight children per current conforming cell. The existing
`plan.max_cells` is the hard budget; the input job must still have no adaptive
plan steps. This h refinement changes field supports and DDL counts. It does
not alter quadrature subdivision or the geometry persisted by the CAD history.
The current result samples fields per analysis cell, so its sample count follows
the h level; an independent visualization mesh control remains open. Gauss/Duffy
is independently selected per certified cell. Only `certified-polynomial-q2-c0` in the Rust
engine currently admits this option. Anisotropic refinement, adaptive error
marking, p/k enrichment, and external-engine support are not admitted.

The near-miss case is a requested h level whose predicted or closed conforming
partition exceeds the job's cell budget; it refuses before solving and leaves
the input feature and job unchanged.

Build the Rust executable and solve the stored filleted pocket:

```sh
cargo build --locked --release --example solve_polynomial_native
python3 scripts/solve_native.py --engine rust --field certified-polynomial-q2-c0 \
  --rust-polynomial target/release/examples/solve_polynomial_native \
  --model docs/reviews/compact-pocket-fillet-rails/native-feature.json \
  --job docs/reviews/compact-pocket-singular/history-job.json \
  --h-level 1 --output results-fillet-h1
```

The optional `--stiffness` switch records the full unconstrained matrix as
block CSR, the nodal loads, the cell-local coefficient indices, and physical
stress tensors at the eight interior points of the two-point tensor rule.
Only the independent reception and field visualization use Python scientific
libraries. The common CLI launcher requires the Python standard library.

The Rust result distinguishes conforming field cells (`cells`) from volume integration boxes or Duffy prisms (`volume_integration_subcells`) and actual weighted volume samples (`volume_quadrature_points`). Boundary quadrature is excluded from both volume counters.
