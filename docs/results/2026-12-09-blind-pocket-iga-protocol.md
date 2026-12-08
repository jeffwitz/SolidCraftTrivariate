# Claim: mechanical comparison of compact and regular blind-pocket fills

## Status

This protocol is frozen before measurement. No result is reported here.
Measurements must use the exact native NURBS bodies produced by the Rust
`blind_pocket` operator, with the same source body and request, once with
`CompactOnly` and once with `RegularOnly`. The external archive named
`comparaison_iga_poche_5_9.zip` was not available in the execution
environment; this study will use the repository's versioned analysis tools
and will not claim to reproduce that archive.

## Question

For the specified circular blind pocket, does the compact five-parent floor
representation remain geometrically valid and mechanically admissible, and
how does its linear-elastic response compare with the regular nine-parent
reference at matched degree, continuity, refinement and quadrature?

This is a quantitative claim about one frozen witness, not a qualification
of all blind pockets or all singular maps.

## Frozen geometry and material

- Rectangular prism: 6 mm by 8 mm by 5 mm.
- Circular blind pocket: radius 2 mm, depth 2 mm, centred at the section
  origin, entered from the upper face.
- The four rational quarter-circle arcs use the exact circle boundary from
  the annular parents constructed by Rust. No Python reconstruction or
  independently fitted circle may replace those parent traces.
- Linear isotropic elasticity: Young's modulus 210000 MPa, Poisson ratio
  0.3.
- Displacement convention: three physical components, Mandel shear scaling
  by `sqrt(2)` for both stress and strain vectors.
- Both representations must come from the same source-body bytes and the
  same pocket request; only the forced fill mode may differ.

## Frozen discretization and loading

- Geometry degree: quadratic NURBS parents as produced by the Rust
  construction.
- Analysis basis: quadratic, with C0 continuity across parent interfaces.
- Refinement levels: 1, 2, 4 and 6 uniform span subdivisions per eligible
  source span. Report the resulting scalar degrees of freedom for each
  representation; compare equal refinement levels and additionally report
  the closest available degree-of-freedom pair.
- Gauss quadrature orders per parametric direction: 5, 8 and 12. Do not
  perturb or regularize the geometric Jacobian at singular points.
- M3 boundary conditions: bottom planar face clamped; 1 MPa uniform normal
  pressure on the remaining top annular face; all other physical boundaries
  traction-free. The exact resultant is 1 MPa times the annular top area.

## Frozen experiments

### M1 — affine patch reproduction

Prescribe the same nontrivial affine displacement field on the complete
physical boundary of each model. Check reproduction at analysis control
points and independent physical samples, constant physical strain and
stress, linear-system relative residual, and force balance. Report maximum
relative reproduction error and residual; the acceptance threshold for each
is `1e-8`.

### M2 — manufactured non-affine displacement

Use the field, in millimetres,

`u(x,y,z) = 1e-3 z * (1 + 0.2x + 0.05y^2, 0.1y + 0.02x^2,
0.3 + 0.07z + 0.03xy)`.

Derive the body force from the same linear isotropic constitutive law and
impose the exact displacement on the physical boundary. Integrate the
displacement and energy-norm errors independently of the solver, using
adaptive subdivision of the actual exported Bézier spans and a fixed
Gauss-20 reference rule on the resulting subcells. Publish q5/q8/q12 error
integrals and refinement-level errors. Acceptance requires a decreasing
energy-error sequence over levels 1, 2, 4 and 6 for both representations;
any failed or indeterminate solve is reported as such, never omitted.

### M3 — top pressure and fixed bottom

Solve the pressure problem defined above at all feasible refinement and
quadrature combinations. Report compliance, strain energy, displacement
norms, reactions, integrated applied load and global force balance. At the
finest common refinement, the relative compliance difference between the
two representations must be at most `1e-3`. For each representation at the
intermediate refinement, the relative compliance change from q8 to q12 must
be at most `1e-5`. Relative global force imbalance must be at most `1e-6`.

## Geometry and analysis admissibility checks

Before interpreting mechanical results, record the source and result body
SHA-256 digests, persistent parent counts, degrees, knot vectors, controls,
weights, exact interface maps, and geometric-volume audit. The compact case
must contain five persistent parents and the reference case nine. Every
non-pocket parent and the four annular traces must match the common source
construction exactly.

For the compact central map, separately report: positive rational weight
certificate; interior orientation certificate; declared boundary singular
set and local order/bound; exact interface and boundary checks; and the
global coverage argument. Mechanical admissibility requires finite
assembled stiffness entries, successful solves, stable quadrature behavior,
and the error/convergence gates above. A geometric certificate alone does
not establish mechanical admissibility.

## Reproducibility and reporting

Record the exact Git tree SHA, Rust/Python versions, numerical-library
versions, command lines, environment, wall-clock durations, CPU count,
quadrature and refinement metadata, and full logs. Keep raw model exports,
solver outputs, and independent integration outputs outside tracked source
files unless they are compact, deterministic regression fixtures. The final
report must include all attempted runs, including refusals, failures,
timeouts and incomplete certificates. No threshold may be changed after
measurement; a changed protocol requires a new dated revision before new
measurements.

