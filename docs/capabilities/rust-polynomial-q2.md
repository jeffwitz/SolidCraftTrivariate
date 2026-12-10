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
