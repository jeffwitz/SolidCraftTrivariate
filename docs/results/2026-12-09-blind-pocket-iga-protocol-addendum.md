# Claim: blind-pocket IGA operational protocol addendum

This addendum freezes implementation details for the already preregistered
M1/M2/M3 comparison. It does not change the question, gates, thresholds,
material, loads or refinement levels in
`2026-12-09-blind-pocket-iga-protocol.md`.

## Frozen native inputs

The two analysis inputs are the complete `native_nurbs_body_v1` files emitted
by Rust `blind_pocket_with_mode`, using the same source recipe and request:

- compact `CompactOnly`: 5 parents, 8 interfaces; SHA-256
  `ea9c24a051cc2feb4011d46269d6d9bf7c7fca7fcfd89603d0199f3173fec020`;
- regular `RegularOnly`: 9 parents, 16 interfaces; SHA-256
  `e1936a0eb200d194df3f668331ef3afa17c92a6716557e5995ad01f3fdf70e76`.

The Rust generator source is final commit
`b664a4e0f8775c1962a72847dfa69ac63ad87b07` (tree
`b2d1feeb27ac0b722e5c850a7d1e9c3640d5650e`). The source recipe
`tests/blind_pocket.rs` has SHA-256
`2a7fcc6c587f9818408ed253057df416eadbed9532cf773d0d7bcb2205aa7829`; the
canonical request has SHA-256
`8e320a639e9a0bcb5c87e00b4685bfb4f64472692bd200c26c9ecabf2f84e243`.
The body JSON files remain outside Git and are never rebuilt or transformed
for the analysis.

The body coordinates are `x in [0,6]`, `y in [0,8]`, `z in [0,5]` mm, with
pocket center `(3,4)` mm. The manufactured field uses centered section
coordinates `x_c=x-3`, `y_c=y-4`, and the body's physical `z` coordinate.
This is a coordinate translation only; it does not change either native body.

## Analysis basis and exact operations

The geometry exported by Rust has degree-one directions in the linear
extrusion axes. Before analysis, those axes are elevated exactly to degree two
in homogeneous coordinates: each degree-one knot span is elevated as a
quadratic Bezier segment and adjacent segments are joined with multiplicity
`2`. This is a basis change only. All parent controls, knots and shared trace
controls are retained as exact fractions during elevation.

After elevation, levels `1, 2, 4, 6` insert `n-1` equally spaced exact
rational knots into every original nonzero span, where `n` is the level.
No parent is split or replaced. Across all interfaces, exact rational checks
require equal tangent degrees, equal normalized knot partitions after the
stored swap/flip maps, and homogeneous face controls equal up to one constant
gauge per trace. C0 assembly identifies only these proven matching trace
coefficients.

The adapter's structural check produced scalar DOF counts:

| Span subdivisions | Compact, 5 parents | Regular, 9 parents |
| ---: | ---: | ---: |
| 1 | 123 | 171 |
| 2 | 352 | 496 |
| 4 | 1,416 | 2,016 |
| 6 | 3,648 | 5,216 |

These are analysis DOF counts after exact quadratic degree elevation, not
persistent control counts in the saved bodies.

## M1 operational run

Run the affine patch with q12 at refinement 1. The affine displacement is
prescribed from exact physical control-point positions; the matching affine
traction is integrated over every distinct physical boundary region. Report
displacement, all strain and stress components, weak residual, total force,
volume and sampled Jacobian sign/range. The earlier M1 run before exact degree
elevation is retained as a preliminary native-degree result and is not the
protocol-compliant M1 gate.

## M2 boundary and error integration

The exact manufactured field is evaluated in millimetres using
`x_c=x-3`, `y_c=y-4`, `z=z`. For `c=1e-3`, its equilibrium body force is

`f = -c * (mu * [0.1 z, 0.04 z, 0.14] + (lambda+mu) * [0.03 y_c, 0.03 x_c, 0.44])`,

with `mu=E/(2(1+nu))` and
`lambda=E nu/((1+nu)(1-2nu))`, in N/mm^3. The exact boundary trace is
projected in the L2 sense onto the shared C0 rational trace basis, using q20
on each physical boundary span; the resulting coefficients are imposed
strongly. The same projected trace is used for q5/q8/q12 at a given
refinement, so solver quadrature does not alter the boundary data.

For the independent error integral, evaluate the exact native maps and
analysis field over each actual knot-span cell with a fixed q20 Gauss rule.
For a cell that touches a declared compact-map corner singular edge, compare
its q20 estimate to q20 on four children split in the two transverse
parametric directions. Continue recursively only in the child containing the
singular corner; integrate the other children with q20. Stop when the total
energy-error and displacement-error integrals change by at most `1e-8`
relative between consecutive subdivision depths, or mark the integral
indeterminate at depth 8. The regular map uses the same q20 cell rule and the
same adaptive check if the error estimate calls for it. No endpoint sampling,
Jacobian regularization or dropped cells are permitted.

## M3 loading

At each frozen refinement and feasible q5/q8/q12 combination, constrain all
control coefficients on the physical bottom planar boundary to zero. Apply
1 MPa inward pressure to the four physical top annular regions only; the
pocket floor and cylindrical wall are traction-free. Report the integrated
load and compare it with the analytic resultant
`48 - 4*pi` N. Use the same quadrature order for volume and pressure
assembly, and report its resultant error separately from force balance.

For the preregistered phrase "intermediate refinement" in the q8/q12
compliance sensitivity gate, use subdivision level 2 (two subdivisions per
original nonzero span). This choice is fixed before M3 measurements; it does
not alter the `1e-5` threshold.

## Adapter and environment

The read-only adapter is `tests/references/blind_pocket_iga_body.py`. Exact
fraction arithmetic is used for knot insertion, degree elevation and interface
compatibility. Float arithmetic is used for quadrature and the independent
elasticity assembly. Record Python, NumPy, SciPy, BLAS thread count, command,
wall time, body hashes and the adapter Git SHA for every run. Failed runs and
the preliminary mixed-degree M1 log remain preserved outside Git.
