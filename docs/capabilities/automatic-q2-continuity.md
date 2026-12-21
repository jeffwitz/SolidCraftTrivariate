# Selective physical C¹ for native polynomial Q2

**Capability.** Optional on the certified Rust path only. Start from the
existing conforming temporary cells, unchanged native geometry, existing
material, supports, loads and Gauss/Duffy plan. For a new automatic native study at h0 the common driver tries the
[straight sweep](recipe-sweep.md) before [physical C¹](physical-grid.md).
This contract describes the polynomial fitted option. See
[field selection](../rtd/how-to/check-field-contract.rst) for result keys. Disabling automatic continuity requests
fitted C⁰. The direct Rust executable keeps its existing field options.
The h level stays independent. A single uniform 3D split creates eight
times as many cells, even where no gradient constraints are admissible.
Neither visual smoothing nor an edit to the parent knots is involved.

For the new [strict curved hex route](curved-hex-analysis.md), test affine
reproduction and independence before adding derivative ties. This existing
option and its singular-map contracts are unchanged.

## Exact sufficient test

Pair complete cell faces by their nine shared Q2 trace IDs after the existing
oriented incidence and subface reconciliation. Use a common corner and
tangent order. Exclude cells carrying collapsed-pole constraints. Compare
exact restricted homogeneous Bézier nets, including weights, after dividing
each by the weight at the common corner. Require identical tangential degrees
and trace controls. For each normalized homogeneous map H form its inward
derivative D in the local unit cell. Subtract D's weight component at the
common corner times H. This gauge adjustment has zero Cartesian derivative
contribution after projection. Require the two adjusted derivative nets
to satisfy D₂ = −r D₁ for one strictly positive rational constant r.

The two physical tangents agree by trace identity. The inward vectors have
opposite directions and scale r. Along each inward Q2 nodal line the
derivative is −3u₀ + 4u₁ − u₂. Set derivative₂ + r derivative₁ to zero at
the nine trace nodes. By tensor polynomial identity the equation holds on
the entire face. Together with the shared trace this gives equal physical
gradients wherever the maps are regular. No gradient value is asserted
on a singular edge. This test is invariant under translation, rotation,
positive scale and constant homogeneous gauge changes within storage bounds.

## Affine tangential transport

When pure scaling fails, try the following identity in the common oriented
unit face coordinates u and v, with inward derivatives on both sides.

    D_b + r D_a + beta(u) H_u + gamma(v) H_v = 0

Require positive constant r and affine beta and gamma. Determine the five
coefficients by exact elimination over the full homogeneous Bernstein nets.
A rank defect, unsupported storage or any inconsistent coefficient retains
C0. This extension requires a constant homogeneous trace weight and skips
rail cells and composed maps. For a weighted field the denominator must
also satisfy the relation. The worker checks its transverse jets and
requires invariance in the active shear directions.

Projection gives the same relation for the physical map. Impose it on
the scalar Bernstein field before the existing lift. In degree d,
the coefficient at i of beta times the derivative equals

    beta(0) (d-i) (P[i+1]-P[i]) + beta(1) i (P[i]-P[i-1]).

Omit vanishing endpoint terms. This stays in the same trace space and
leaves every Q2 face value available locally. No knot or geometry changes.
Physical gradient equality holds wherever the maps are invertible.
The regression checks every independent basis gradient off the node grid
on oriented, translated and scaled pairs.

Try the joint system first. If the lift coefficients cannot be packed,
retry a local selection. Preserve pure scaling first. Group the unknowns coupled by those rows.
Sort candidate shear faces by decreasing max(r,1/r), with stable ties.
Admit a whole face only if none of its groups has been used by another
shear. This deterministic independent set trades coverage for locality.
It is not a maximal-accuracy criterion. The unrestricted joint trial on
the crossing exceeded the strict round-trip budget even after wide elimination.

For coupled shear rows use sparse largest-coefficient pivots in arbitrary
precision, verify the nullspace exactly and pack each coefficient with
the same storage rules as nodal conversion. Essential conditions
then act on that stored representation. Failure to pack remains an error.

## Limits and checks

Unsupported shear, varying transverse ratio, unmatched degree, collapsed pole or
unrepresentable scale keeps the C⁰ trace. The rule is sufficient only.
Resolve all accepted equations together with the existing exact sparse
nullspace and impose essential values on the resulting lift. Refuse failed
elimination or failed solve. The solver expands displacements back to the
original nodal layout. Stiffness diagnostics refer to that original layout.
For a translation the internal gradient equations do no work, so the total
reaction uses the full residual. This is not an independent balance test.

Run `cargo test --release --lib automatic_continuity` for 50 generated affine
pairs with different origins, dimensions, axis permutations, tangent
orientations and gauges, plus 50 sheared pairs and cross-dependent near misses. A successful geometric
test establishes compatibility, not improved accuracy. Compare both modes
under refinement, especially near singular boundaries.

For conditioning, build the same equations in Bernstein coordinates.
The inward derivative is twice the first difference. Eliminate shared
endpoints first, resolve homogeneous supports on complete face traces,
then evaluate the exact tensor lift at the original Q2 nodes. This keeps
the stiffness operator, loads and visualization in their original basis.
`scalar_dofs` counts those original nodes. `independent_scalar_dofs`
counts the independent scalar coefficients before supports.

Append `--auto-continuity` to `scripts/solve_native.py` with
`--engine rust --field certified-polynomial-q2-c0`. Other profiles reject
the option. Omit it for the original space.

## Non-dyadic uniform refinement

Use `--subdivisions N` instead of `--h-level L` for N equal pieces along
each axis of every certified analysis cell. A positive integer is required.
The option applies with or without automatic continuity. Refuse mixed
options, integer overflow and partitions exceeding the job's cell budget.
The same exact restriction and orientation logic applies. The job and
parents remain immutable. The result gives `analysis_subdivisions` and
only supplies an h level for powers of two. FieldCraft exposes counts
1 through 8, including non-dyadic counts. Run the polynomial library
tests for 50 transformed multispan pairs at three subdivisions, the
independent tensor dimension check and the invalid budget cases.

## Conditioning and coefficient storage

When the first elimination extrapolates (negative weights), the conditioned
kernel reorders pivots for the same continuity equations. Rank and constraint
checks remain exact. If checked i128 arithmetic overflows during Bernstein
to nodal conversion, recompute the cell with arbitrary precision rationals.
Only pack the final solver coefficients. When a reduced fraction cannot fit,
use the shared simplest_rational_between routine within a quarter of the
distance to each neighboring binary64 value around the rounded coefficient.
Check that casting and dividing the stored pair yields that same finite
nonzero value. If separate integer casts change that quotient, try the
exact dyadic representation of the rounded float. When neither fits,
search a closed rational interval of absolute radius 2^(-JET_PACKING_BITS)
around the exact dimensionless coefficient. Verify this last bound by
exact subtraction. This can round tiny terms to zero. Refuse a failed
bound. Geometry and jet construction remain exact. The bound applies per
fallback conversion before floating evaluation, not to the propagated
solution or to gradient jumps. Check the physical traces separately.

A converged algebraic residual does not qualify local stress peaks. Check
one-sided traces at remaining C⁰ interfaces, especially on thin spans.

## Experimental numerical trace extension

A separate test worker starts with a matching h0 rail-network study,
its native feature and its mechanical job (homogeneous, fully clamped
support and nonzero traction). It reuses the certified cell layout,
material, existing rail corrections and Gauss/Duffy assembler. The
desktop defaults and persistent CAD data stay unchanged.

For each paired face of the temporary conforming partition, transport the
face coordinates through the declared flips and permutation. The C⁰
space shares the displacement trace. For a common physical normal n, form
the difference of the two rows of directional derivatives
`dN/dξ · J⁻¹ n`. Use the real rational geometry and include denominator
and rail correction derivatives in the field. Merge shared columns and
normalize each difference row. A zero normal derivative difference then
completes the tangential derivatives already shared by a smooth trace.

Keep the exact geometric transition tests. For other faces, use pivoted QR
on 7 × 7 interior Gauss sites with a numerical rank threshold of 1e-9.
A tensor Q2 face provides nine scalar transverse modes. The automatic
trial takes faces of rank at most nine and also tests extreme changes
of normal scale. Measure thickness as the reciprocal norm of the
corresponding row of the inverse Jacobian at the face center. Use the
larger of the two reciprocal thickness ratios. Split at the largest
multiplicative gap only when it spans at least two decades and the
upper group begins at or above the inverse square root of the rank
threshold. This last rule is an experimental conditioning heuristic.
Higher rank can constrain displacement traces as well as derivatives.
Even small ranks on individual faces can lock a connected component.

Project the extra rows through the existing lift. In the automatic trial
look for a separated tail of singular values both on each face (after
the first nine modes) and on the projected network (from the first mode).
On the network divide by the largest singular value first, since the
coefficient lift can amplify all rows. At the first drop by a factor
of at least 100 from a value ≥1e-9 to a value ≤1e-7, retain the leading
rank. Otherwise use the pivot cutoff above on the face or the relative
singular value cutoff on the network. Restrict the dense network check
to touched columns and at most 4096 rows and columns each. Choose
actual independent rows by pivoted QR and eliminate in sparse batches.
The separate face and network checks matter. Individually well-resolved
rows can be nearly dependent after projection through earlier joins.

With `--float`, include support equations before
elimination and check the normalized residual of the geometric constraints
before packing the coefficients with the existing bounded rational
conversion. A further check on *all* selected faces applies the resulting
basis to 23 separate seeded points per face. Reject nonfinite or excessive
normalized defects (>1e-6), incompatible incidences, inconsistent clamps,
excessive fill, failed factorization, nonpositive work or relative projected
residual above 1e-8. These checks give numerical evidence only. They
cannot certify an identity on the complete face or exclude locking.
The experiment uses SciPy for the reduced linear solve.

Directional h refinement links tangential axes across each oriented
incidence. Exclude components touching lifted, weighted or singular cells.
Increment the number of equal intervals on the eligible direction with the
largest physical corner chord times the square root of its cell count
divided by its present interval count. Limit each direction to 32 intervals.
Subdivide the temporary cells using rational restrictions. The study copy
raises its cell budget to accommodate the explicit split request.
Recompute the trace classification after subdivision. A coarse face counts
as matched only if every child face matches. Report new internal faces
separately. Split counts are increments across directional components,
not uniform h levels.

Run from the repository root with an existing study directory containing
`feature.json`, `job.json` and the matching `solution/result.json`.
Use a fresh destination for each run. Keep large operators outside Git.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=scripts
mkdir -p build/trace
python3 scripts/experiments/run_trace_trial.py "$study" build/trace/coarse
python3 scripts/experiments/trace_solve.py build/trace/coarse base
python3 scripts/experiments/trace_check.py build/trace/coarse base
python3 scripts/experiments/run_trace_trial.py "$study" build/trace/six --splits 6
python3 scripts/experiments/run_trace_trial.py "$study" build/trace/fine --splits 24 --float --vtu
python3 -m unittest discover -s tests -p test_trace_jets.py
cargo test --profile iter --lib automatic_continuity
```

The seeded suite checks 50 translated, axis-permuted and scaled shears,
including oriented neighbours, affine modes, withheld points, mismatched
geometry refusals, scale screening and split accounting. Inspect
`auto.json` and `auto-audit.json`. The latter samples the two one-sided
stresses on a separate 4 × 4 grid and probes open cells at increasing
proximity to their boundaries. Neither a jump nor a sampled maximum is an
error estimate. The optional `full` and `rail` trials use the
initial QR-only method as negative controls for overconstraint. Never infer admissibility from solver convergence.

The optional `--vtu` switch uses the native VTK exporter and requires
the Python VTK bindings. It writes `auto.vtu` with independent samples
on opposite sides of a cell interface. See the [locking
diagnostic](../blockers/2026-12-15-full-jet-locking.md) for limits on use.

## Experimental open-face derivative extension

**Scope.** This numerical trial starts with the preceding oriented, matching
C⁰ trace problem, a single homogeneous isotropic material, homogeneous
supports and prescribed surface tractions. Keep the same certified geometric
maps, rail basis, independent unknowns and load vector. Use exactly the
same fresh trial directory throughout. The result requires a custom
evaluator. Its coefficients alone no longer describe the displacement.

**Why change the basis?** Imposing every derivative equation on a fixed
low-degree field can lock it. See [Collin, Sangalli and Takacs on
analysis-suitable gluing](https://www.sciencedirect.com/science/article/abs/pii/S0167839616300565)
and [Weinmüller and Takacs on approximate gluing](https://arxiv.org/abs/2202.04516).
Our penalty control adds the integral of the squared jump in physical
normal derivative times the shear modulus, harmonic normal thickness and
a multiplier. It uses the conservative face subset. Related work includes
[multipatch spectral stabilization](https://www.sciencedirect.com/science/article/abs/pii/S0045782522000615).
A different construction uses the idea of [distance factors for boundary
conditions](https://arxiv.org/abs/2104.08426). The metric extension below
is our experimental 3D construction. These references do not validate it.

### Construction

Let A receive the derivative from B. Use normalized cell coordinates,
oriented face parameters t, face side s and signed distance d = ξₖ − s.
For a unit parametric step into the k direction define

    Δ(t) = (∇ₓu_B) ∂ₖX_A − ∂ₖu_A
    h_i = 1 / ‖row_i(J_A⁻¹)‖
    A(t) = Σ_{i≠k} (1 + (h_k/h_i)²) / [t_i(1−t_i)]²
    δu = d (1−|d|)² Δ(t) / (1 + d² A(t))

Use unextended derivatives from both cells at corresponding points.
On the open target face the correction has zero value and derivative Δ
along k. Tangential derivatives already agree through the C⁰ trace.
On other regular open faces the value and first derivatives vanish for
bounded smooth data. Thus several contributions can be added together.
At corners the limit can depend on the path. Do not infer global C¹,
finite singular stresses, or integrability from open-face checks.

Select the lower center normal-to-minimum thickness ratio, breaking
ties by normal thickness. The conservative trial skips ratios over 50,
singular corners and rails without a lift or lying in the face. The graded
trial also accepts thin cells and a regular receiver opposite an excluded
cell. The transverse trial additionally allows a receiver with a single
rail ending at a face corner. When the donor has a single singular rail
lying in the interface, require a regular receiver. Multiply the corresponding
term of A(t) by 1/r² with r the oriented distance to that side. The
correction then has width O(r²). For a simple donor with Δ = O(1/r)
and tangential derivative O(1/r²), integration of the squared normal
derivative over d costs O(r²/r²) and the squared tangential term
O(r⁶/r⁴) away from other singularities. The untreated O(r) width
would permit a logarithmic divergence. This local estimate requires the
stated bounds and a regular receiver. It does not certify every corner.
The filename prefix `bounded` identifies this taper only. Other cases
remain untreated. These are
experimental screens. A singular inverse, nonpositive sampled Jacobian
or empty plan must abort the trial.

Use centered tangential differences with step min(1e−5, t/1000, (1−t)/1000)
in normalized parameters. Compute the full stiffness difference between
extended and initial fields at identical samples, including cross terms.
Add it to the Rust operator before projection and solution. The base rule
retains its certified Gauss/Duffy policy. The difference uses tensor
Gauss q with a quartic substitution towards each additional target face
and 2q+1 points on that axis, splitting the interval for opposite faces.
This correction has no certified quadrature error bound. Check order
sensitivity and probe inside thin layers separately.

### Reproduction

Use the preceding trial directories, with single-thread BLAS and
PYTHONPATH=scripts. Each command consumes the same geometry and job.

```sh
d=build/trace/coarse
python3 scripts/experiments/trace_penalty.py "$d" 1 10
python3 scripts/experiments/trace_check.py "$d" penalty1
python3 scripts/experiments/trace_check.py "$d" penalty10
python3 scripts/experiments/trace_lift.py "$d" 7
python3 scripts/experiments/trace_lift.py "$d" 7 --graded
python3 scripts/experiments/trace_lift.py "$d" 11 --transverse
for d in build/trace/coarse build/trace/fine; do
    python3 scripts/experiments/trace_lift.py "$d" 7 --transverse
    for tool in trace_lift_check trace_offsets trace_layer trace_lift_vtu; do
        python3 "scripts/experiments/$tool.py" "$d" bounded7
    done
done
```

The audit samples open faces on a separate 4 × 4 grid. The face identity
is built into the formula, so also check interior evaluations approaching
each side and at ¼, 1 and 2 times the local decay length. The offsets are
parametric fractions, not equal physical distances. VTU keeps separate
samples per cell, inset by at least 1e−5 in normalized coordinates and
further displaced near declared singularities. Do not read the display
as a boundary trace. The seeded shear tests check affine reproduction,
oriented neighbours and interior derivatives. The quadrature tests check
volume, affine strain energy and rigid rotation.

## Local stress acceptance diagnostic

For a flat traction face away from other physical boundaries, take a
rectangular subdomain of half-width R and depth R inward from the face.
Assume the entire box belongs to the homogeneous solid. Transfer computed
displacements to five artificial faces and prescribe the original constant
traction on the sixth. Use scikit-fem elasticity independently in physical
coordinates. Check every transferred point against the native chart. Refuse
unlocated samples. Keep one-sided stress values, including the full stress
tensor, at the center of the outer face and at fixed interior depths.
This tests local equilibrium conditional on the artificial boundary values.
It cannot certify global error or a continuum maximum.

Engineering screen for the crossed study, before submodel runs. At the
observed layer peak projected onto the loaded end near (-13,-13,50) mm,
test R = 0.5, 1 and 2 mm with 3 and 5 quadratic bricks per axis, then
7 if necessary. The local FEM solves have 450, 2,430 and 7,098 free
displacement DOFs respectively. Compare at depths 0 and 0.1 mm. Require the last two local
meshes and the two largest boxes to agree within 0.1 MPa in von Mises,
and the candidate one-sided field to agree within 0.1 MPa with the local
solution and prescribed surface traction. A miss or unresolved control
leaves the peak unqualified. Test an exact affine load on 50 translated,
permuted and scaled boxes, and refuse nonpositive sizes and invalid samples.

### Experimental affine-complete rational space

This offline Python diagnostic consumes the same revision's feature.json,
job.json and auto.json (native parent controls, mechanical data and
certified cell domains respectively). It assumes those inputs correspond.
It does not replace the Rust solver, recertify geometry or alter the CAD.
Use one full clamp, one constant feature traction and a homogeneous
isotropic solid. Restrict each axis to one nonempty span of degree 1–3.
The mechanical degree is at least two by default. The native-degree
control permits linear axes. Neither option adds a geometry knot.

At tensor interpolation nodes sample the homogeneous numerator P and
weight W. Using nodal Lagrange polynomials Lᵢ, take functions Lᵢ Wᵢ/W.
Consequently any scalar affine field a + b·X has numerator aW + b·P.
Check the constant and three centered, scaled coordinate vectors through
the reduced basis **before** clamping. The same transform acts independently
on each displacement component, giving twelve vector fields. Require
defects below 1e-8 for reproduction and 1e-7 for constraint elimination.
These numerical checks are independent of load accuracy.

Align the two face domains using the native orientation. Identify nodal
values directly for equal degrees and proportional weights. Otherwise
enforce equality by rank reduction on an 8 × 8 grid. Clearing denominators
gives degree at most six per axis for the value identity. Numerical rank,
derivative matching and rail compatibility remain floating-point trials.
For selective C¹ retain transverse derivative equations only at low rank
(at most the smaller face size) with at most six significant entries per
pivot row. Check jumps on separate points. At simple singular rails require
the field derivative along the sampled kernel of the Jacobian to vanish
when using --rails. Retain transverse Duffy integration or the declared
corner sectors. Refuse unsupported patterns and nonpositive sampled
determinants. No new integrability certificate follows from these checks.

With --balance, penalize the physical normal derivative jump and the
prescribed traction residual including the load term. Weight the former
by Young's modulus times harmonic normal thickness and the latter by
local normal thickness divided by Young's modulus. --center tests thickness
at the cell center for the jump. --screen separately eliminates strongly
amplified derivative directions using a trial factor of 100 relative to
the center. These alter the discrete equations. The reported strain energy
uses the original stiffness. Residual and reactions refer to the modified
system. Preserve failed solves. The nonzero traction work uses the job
order, the volume and penalty terms use the CLI order.

From the repository root with NumPy, SciPy and scikit-fem installed,
set D to the input directory and run

```sh
export PYTHONPATH=scripts:scripts/experiments OPENBLAS_NUM_THREADS=1
python scripts/experiments/affine_space.py "$D" 8 --smooth --rails --balance 1
S=balanced1.0-rail-smooth8
python scripts/experiments/affine_check.py "$D" "$S"
python scripts/experiments/trace_load_check.py "$D" "$S" 8
python scripts/experiments/trace_submodel.py "$D" "$S" --center -13 -13 50 --radii 0.5 1 2 --orders 3 5 7 --depths 0 0.1 --probe -13 -13 50 --probe -13 -13 49.9
python scripts/experiments/affine_equilibrium.py "$D" "$S" --center -13 -13 50 --radius 2
python scripts/experiments/trace_lift_vtu.py "$D" "$S"
```

The last two diagnostics require the box assumptions above for equilibrium
and VTK for export respectively. For zero body force, fit symmetric affine
stress in physical coordinates to volume samples in the compliance norm.
Constrain divergence to zero and the entire +Z face traction to the
constant applied vector. The other five faces are artificial displacement
boundaries. The sampled gap includes reconstruction error. It gives
neither a guaranteed upper bound under numerical integration nor an
estimate for the full body. Keep the reconstructed tensor separate from
the one-sided mechanical fields.

### Map-driven transverse trial

Use the preceding offline command with `--mixed` and optionally
`--enrich`. Keep `--balance 1` for the diagnostic. Output names gain
the prefix `mixed-` or `enrich-mixed-`. Do not combine mixed assembly
with `--screen` or `--center`. This trial is outside the desktop path.

For each local coordinate k use the norm of row k of the inverse
Jacobian as inverse normal thickness in the unit cell. Compare its
face median with its center value. The inherited factor of 100 is a
dimensionless screening heuristic. A uniformly thin affine cell does
not trigger it. Rotation preserves the norm and uniform scaling cancels
in the ratio. This is a sampling diagnostic, not a regularity proof.

* With enrichment, sample the six faces on a 5 × 5 open Gauss grid.
  Raise the field degree once per affected axis, up to four. Re-evaluate
  homogeneous data from the original parent. Keep the existing rational
  denominator and CAD. Use more trace samples when the sum of field
  degrees requires it. This trial assumes invertible sampled Jacobians.
* For stabilization use the sum of both inverse thicknesses on the
  oriented interface at the penalty quadrature points. On triggered
  interfaces add the positive part of the center thickness minus face
  thickness, both harmonic, to the existing jump weight. Factor the
  weighted physical derivative jump by a local SVD, dropping only
  roundoff-sized singular values. Keep the remaining rows B as auxiliary
  variables with equations B u − z = 0 and force contribution Bᵀ z.
  This avoids explicitly squaring large derivative coefficients in the
  added term. Keep the original displacement space. Count auxiliary
  variables separately. Require relative projected force and auxiliary
  residuals below 1e-8, scaling the latter by the larger of the auxiliary
  norm and the square root of absolute load work.

The seeded controls in test_affine_space exercise 50 rational two-box
solves and 50 curved chart changes. Check the factor against direct
assembly on the small systems, check physical affine modes, and vary
orientation, end, dimensions and location. Refuse invalid metrics and
unresolved systems. Neither these controls nor trace continuity qualify
local stresses on a general assembly.

### Offline physical-coordinate products

Follow the [physical completeness review](../reviews/map-trace-literature.md).
The full small-system control multiplies each globally coupled scalar
function by the three physical coordinates. If V contains constants and
coordinates before supports, V + xV + yV + zV contains every scalar
quadratic. Products inherit matching values and any matching physical
first derivatives. Differentiating a product only adds the scalar function
times a Cartesian unit vector. On a bounded solid this preserves H¹
membership of already admissible functions. This argument does not certify
a new singularity or quadrature rule.

The operational trial is smaller. Add `--product` to the mixed study
command above. After homogeneous clamping, mark cells meeting the existing
compression rule and having unresolved physical quadratic gradients.
Use a 5³ Gauss grid, determinant-weighted samples and all six symmetric
monomials in centered, scaled coordinates. Reject invalid metrics,
unresolved local rank, no qualifying cells, or more than 4000 candidate
scalar products. This experimental dense budget leaves the original
solution untouched. Select all coupled supports incident on marked cells.
Estimate the independent gradient directions modulo local base gradients
by pivoted Cholesky on a Gram matrix (relative threshold 1e-12).
Evaluate a retained product on its whole support with a common coordinate
origin taken at a free pivot. Product coefficients are not translations
and are excluded when summing forces and reactions.

Use `--protect` instead to add six combinations of omitted columns,
formed from centered pivot coordinates and symmetric coordinate products.
Reject insufficient coefficient rank. This restores those combinations
modulo the original space. It does not imply full quadratic reproduction
outside the marked region or across an incompatible Dirichlet condition.
Rank decisions in floating point can select different columns under a
change of frame. This is a diagnostic, not a qualified production profile.

Reproduce with the preceding D, Python environment and study inputs.

```sh
python -m unittest discover -s tests -p test_product_bending.py
python scripts/experiments/affine_space.py "$D" 12 --smooth --rails --mixed --balance 1 --protect
S=protected-product-mixed-balanced1.0-rail-smooth12
python scripts/experiments/product_audit.py "$D/$S.json"
python scripts/experiments/affine_check.py "$D" "$S"
python scripts/experiments/trace_load_check.py "$D" "$S" 8
```

Use the same submodel and VTU commands as above. The product audit
uses separate 7³ points and independent cellwise fits of the six physical
quadratic gradients. In column order it reports the cell index, base and
full before clamping, base and full after clamping, and the trial after
clamping. A local fit is necessary but insufficient for a global field.
A large residual on a clamped cell can be legitimate.

The bending test loads two rationally parameterized boxes by exact surface
tractions and removes the six rigid modes. The linearly varying bending
stress is combined with constant axial compression. The singular chart
has determinant y + 2t(1−y) in unit coordinates. Near t=y=0 this is
comparable to t+y, giving integrable stiffness for bounded parametric
gradients. Test transverse Duffy there. Separate controls exercise an
entire compressed face, mixed denominators, actual C¹ coupling, support
preservation, coefficient reconstruction, 50 seeded transformations and
negative cases. No exact displacement field is injected into the solve.

### Offline protected-product Schur solve

For the preceding mixed protected trial, pass `--schur` to separate
the protected displacement columns from the sparse factorization.
Use the same geometry, supports, product coefficients, quadrature and
penalty weights. The partition comes from the actual number of extra
product columns times the spatial dimension. Auxiliary variables stay
in the core. In the reordered matrix with blocks A, B, C, D, compute
Z = A⁻¹B with two refinement steps and S = D − CZ. The columns
(−Z, I) cancel the core equations. After eliminating auxiliary variables
they are energy-orthogonal to the unprotected displacement space for a
symmetric operator. Scale by the diagonal of S and whiten in the
eigenbasis of its symmetric part. Keep the actual reduced matrix for
the solve. Refuse nonpositive energy or numerical dependence rather than
dropping protected directions.

Evaluate the projected force and auxiliary residuals on the reconstructed
system in extended precision. Use pairwise sums for the long stiffness
rows of the protected variables. Allow up to twelve iterates and require
both existing relative defects below 1e-8 with positive load work.
The check concerns the in-memory state before float64 field serialization.
The direct comparison path retains its original refinement loop.

```sh
python scripts/experiments/affine_space.py "$D" 12 --smooth --rails --mixed --balance 1 --protect --schur
S=schur-protected-product-mixed-balanced1.0-rail-smooth12
```

Use the same interface, traction and local submodel checks as above.
The independent test_product_schur suite eliminates auxiliary variables
first on 50 seeded systems of varying size, protected
block width and column scales. It checks solutions, orthogonality and energy
normalization. A separate projected system checks support reactions.
Dependent and nonpositive borders must fail.

### Offline matched transverse derivatives

Add `--matched` to an `affine_space.py --smooth` run. The file prefix
becomes `matched-`. This changes only the experimental numerical filter
on wide rows. Keep the existing rank and trace checks. For a face with
identical oriented nodal IDs, one line of degree p on the first side
and one of degree q on the second share a trace node. The two lines
therefore contain p + q + 1 distinct values. On parallel transverse
directions of constant relative length, differentiating both lines and
equating physical derivatives can require all these values. In particular
two cubics can legitimately require seven.

For rows wider than six, require this degree bound and compare the two
outward transverse Jacobian columns after orientation. Fit one positive
relative scale with opposite sign, checking the relative discrepancy
at each point against 1e-10 on an independent tensor Gauss grid of
at least nine points per direction. Reject zero columns, shear, varying
relative scale or incompatible numbering from this extension. Retain the
existing sampled derivative equations. This is a floating-point screen,
not a proof of C1 on the closed face or a guarantee against locking.
No geometry or production solver changes.

The optional product selector now bounds its dense Gram array at
512 MiB and uses in-place pivoted Cholesky. Additional arrays and
sparse solver storage are outside that budget. The rank tolerance stays
unchanged. Rebuild the same joins in `product_audit.py`.

Run `python -m unittest discover -s tests -p test_matched_jets.py`.
Fifty seeded rational pairs vary position, scale, axis and thickness.
Check independent cubic endpoint differences, interior gradients and
affine reproduction. Reject oversized rows and mismatched maps.
