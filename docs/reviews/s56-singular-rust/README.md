# Rust reception on native compact pockets

The fixtures replay the native sharp pocket and its opening fillet on the
same five persistent parents. Both solvers use polynomial Q2 displacements
with C0 coupling. The sharp-pocket rational Q2 result from S5.5 belongs to a
different field space. The Rust production path uses exact native certificates
and has no Python numerical dependency. The independent reception uses the
existing SciPy assembler, including its polynomial Bernstein field and local
Duffy integrator, with the original Rust-generated geometry.

## Comparison

For a displacement in one scalar component, let `b` be the global coefficient
vector in SciPy's Bernstein basis and `d` the Rust nodal values. Construct
`d = P b` by evaluating the tensor Bernstein basis at the 27 Q2 Lagrange
nodes in each cell's chart. Shared rows must agree exactly after summing indices
in the prescribed topological coupling. No physical coordinate tolerance is
used. For three components apply the Kronecker product with the 3×3 identity.
The comparisons use `Pᵀ K_Rust P` and `Pᵀ f_Rust`, including constrained
rows before elimination. Matrix sensitivities use full Frobenius norms in
this same Bernstein basis. They quantify changes relative to Duffy q16.

Stress comparisons evaluate the SciPy field independently using the Jacobian
of the native rational geometry at the eight interior coordinates reported by
Rust for each cell. The stress tensor is in MPa. ParaView contains point
displacements and subcell-center strains and stresses. Coincident interface
values across cells retain their separate one-sided stresses. Surface
traction is integrated directly with the face area element; it does not
contain the inverse volume Jacobian. Five lower-cap faces define the clamp
and four upper annular faces receive uniform traction. The separate boundary
audit checks the area, centroid and the complete vector of integrals of trace
basis functions with tensor quadratures q8, q12, q16 and q24. The exact
planar areas are 100 mm² below and 100 − πr² mm² above, with r=2 mm or
2.125 mm after treatment. These checks cover constant tractions on the named
caps. Interior point stresses do not certify stresses directly on a singular rail.

## Reproduction

Build the Rust solver, then run in an environment providing Python, NumPy,
SciPy, SymPy and VTK. The output directory must be new.

```sh
cargo build --locked --offline --profile iter --example solve_polynomial_native
python3 docs/reviews/s56-singular-rust/reproduce.py reception-s56 \
  target/iter/examples/solve_polynomial_native
```

The [frozen protocol](protocol.md) gives the acceptance thresholds.

## Independent reference

The ten SciPy simulations completed. At q16 the sharp pocket has 123 scalar
coefficients, 294 free vector coefficients and 0.03529655139573879 N·mm
energy. The filleted pocket has 171 scalar coefficients, 438 free vector
coefficients and 0.03451224779957796 N·mm energy. Both cases used the same
bottom clamp and constant top traction, E=74,500 MPa and ν=0.27.

| Geometry | Tensor q8 vs Duffy q16 | Tensor q12 vs Duffy q16 | Duffy q8 vs Duffy q16 | Duffy q12 vs Duffy q16 |
|---|---:|---:|---:|---:|
| Sharp | 4.4820e-2 | 2.1619e-2 | 7.6444e-6 | 1.8026e-8 |
| Filleted | 3.1078e-2 | 1.4847e-2 | 1.1533e-6 | 2.2836e-9 |

These are measured relative Frobenius differences between the full SciPy
stiffness matrices assembled in polynomial Bernstein coordinates. At q12,
the relative difference of the support trace integration vector from q24
was 9.47e-10, and the relative error of its total area was 2.87e-10.
