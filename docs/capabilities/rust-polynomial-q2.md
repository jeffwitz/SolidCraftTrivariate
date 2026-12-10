# Rust polynomial Q2 displacement on regular native geometry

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

Build the Rust executable and solve the stored filleted pocket:

```sh
cargo build --locked --release --example solve_polynomial_native
python3 scripts/solve_native.py --engine rust --field certified-polynomial-q2-c0 \
  --rust-polynomial target/release/examples/solve_polynomial_native \
  --model docs/reviews/compact-pocket-fillet-rails/native-feature.json \
  --job docs/reviews/compact-pocket-singular/history-job.json --output results-fillet
```

The optional `--stiffness` switch records the full unconstrained matrix as
block CSR, the nodal loads, the cell-local coefficient indices, and physical
stress tensors at the eight interior points of the two-point tensor rule.
Only the independent reception and field visualization use Python scientific
libraries. The common CLI launcher requires the Python standard library.
