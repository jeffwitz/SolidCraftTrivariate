# Two-level quadratic THB on native geometry

**Capability, experimental.** Use the Rust example solve_polynomial_native
with --certified auto --subdivisions N --thb X Y Z FREE_TARGET. The focus
is a point in mm. The target counts free displacement components after
supports. N is the even fine count per direction, at least four. The
coarse count is N/2. Keep the existing job, native certification, traction
and full-region homogeneous support contracts. The result exports nodal
values on the fine integration grid. Neither the CAD history nor the job
schema changes.

## Hierarchy

Each original exact conforming analysis cell is an open quadratic tensor
chart. Use simple internal knots (parametric C¹) and join chart faces C⁰.
Number trace splines by their Greville points on the shared oriented
Q2 lattice. Compute the distance from the focus to each mapped coarse
cell centre and rank in units of QUANTUM. Mark increasing distance
prefixes, grouping ties. The fine activation threshold is the largest
distance over all incident coarse cells of the global support. The
deactivation threshold of a coarse column is the largest threshold of
its nonzero children. Count free components at each event using the
Greville points on supported chart faces. Prefer the smaller radius on
equal budget error. Exclude the fully fine grid. The target is advisory.

Represent every coarse function by dyadic knot insertion on the fine
grid. Replace active fine rows of this prolongation by independent
unit rows, dropping empty columns. Evaluate the resulting splines at
fine Q2 nodes with exact dyadic weights. Check the partition of unity
and equal rows on every shared node. On each face equality at the nine
Q2 nodes implies equality of the polynomial traces. All functions are
linear combinations of the admitted cell fields, so no additional map
singularities are admitted. Integrate on the complete fine grid with the
existing automatic local quadrature. This saves unknowns relative to
the full fine basis but does not reduce integration work.

## Limits and checks

Refuse invalid parameters, unsupported collapsed poles, incompatible
trace masks, absent local splits, failed field checks and mismatches
between predicted and eliminated support rank. The pilot excludes
automatic interchart jet constraints and matrix export. It has no GUI
selector or residual-based marking. The integration budget applies
before truncation. No new geometric tolerance.

Run cargo test --release --lib mechanical_job::polynomial. The tests
include 50 translated, rotated, scaled and gauged affine pairs with
different interface orientations, analytical traction energy and
reaction checks, dyadic polynomial identities and invalid requests.
