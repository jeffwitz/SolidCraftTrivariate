# Selective physical C¹ for native polynomial Q2

**Capability.** Optional on the certified Rust path only. Start from the
existing conforming temporary cells, unchanged native geometry, existing
material, supports, loads and Gauss/Duffy plan. SolidCraft 0.6.20 plugin studies and new FieldCraft studies request
selective C¹ by default with the certified Rust engine. Unchecked, the
same control requests C⁰. The reference CLI keeps C⁰ unless requested.
The `scripts/solve_native.py --desktop` profile defaults to selective C¹.
The h level stays independent. A single uniform 3D split creates eight
times as many cells, even where no gradient constraints are admissible.
Neither visual smoothing nor an edit to the parent knots is involved.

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

## Limits and checks

Shear, varying transverse ratio, unmatched degree, collapsed pole or
unrepresentable scale keeps the C⁰ trace. The rule is sufficient only.
Resolve all accepted equations together with the existing exact sparse
nullspace and impose essential values on the resulting lift. Refuse failed
elimination or failed solve. The solver expands displacements back to the
original nodal layout. Stiffness diagnostics refer to that original layout.
For a translation the internal gradient equations do no work, so the total
reaction uses the full residual. This is not an independent balance test.

Run `cargo test --release --lib automatic_continuity` for 50 generated affine
pairs with different origins, dimensions, axis permutations, tangent
orientations and gauges, plus the sheared near miss. A successful geometric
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
nonzero value. Refuse an unavailable representation. Geometry, physical
jet equations and essential constraints remain unchanged.

A converged algebraic residual does not qualify local stress peaks. Check
one-sided traces at remaining C⁰ interfaces, especially on thin spans.
