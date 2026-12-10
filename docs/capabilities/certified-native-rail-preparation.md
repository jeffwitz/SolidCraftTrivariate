# Certified span preparation for polynomial C0 displacement

Kind: Capability.

## Inputs and geometry

Use a replayed, audited native NURBS body with existing constructor evidence
of injectivity and material coverage. Each homogeneous weight must be
positive. Store no temporary cuts in the native body. Analysis preparation
closes an exact tensor grid under the oriented affine interface maps and the
bounds of design-side regions using the existing native conforming-view
restriction routines. Budget, extraction or coefficient-storage failures
refuse the operation. Native parent degree and homogeneous controls are
independent of the displacement field.

The cached geometry has to match its reconstructed definition. Native
structure validation checks the rational traces, each rectangular region and
the cover of each side. Interface coorientations must be opposed. NURBS
volume validation guarantees at least C0 continuity at interior knots.

## Trial space and incidence

Each restricted cell carries a triquadratic polynomial displacement with one
scalar coefficient at each of its 27 tensor interpolation nodes. Nodes within
a parent are keyed by exact parent coordinates. An interface maps the nine
trace nodes per cell by its specified axis permutation, reversals and
interval scaling. The normalized rational node sets on both sides must
coincide. A mismatch refuses coupling. Physical point proximity plays no
role in ownership. Every introduced knot is temporary.

## Volume certificate

On each cell use the exact tensor Bernstein representation of the homogeneous
Jacobian numerator N = det(H_u,H_v,H_w,H). The physical normalized-cell
Jacobian is N/W⁴, where W is bounded above and below by the largest and
smallest positive homogeneous weights. A candidate rail is a complete
parameter edge on which every coefficient of the restricted numerator
vanishes. This profile admits disjoint parallel simple rails and regular
cells. Crossing rails, a collapsed face, interior folds and unproved
positivity are refused.

The proof permits up to six successive binary halvings along cycling axes.
A closed regular proof leaf must have strictly positive coefficients. A
singular proof leaf has one incident rail, zero coefficients on that rail,
and strictly positive coefficients everywhere else. In its transverse inward
coordinates (s,t), the Bernstein representation of s+t has an identical
zero pattern. The minimum and maximum of the finite positive coefficient
ratios bound N/(s+t). The dyadic affine leaf maps and the weight bounds
preserve positive finite lower and upper constants in the original cell.
The proof gives positive inward derivatives on the entire rail, including
its endpoints. A matrix of rank at most one has a zero cofactor matrix,
so its determinant cannot have these first derivatives. On each certified
rail the geometry has rank exactly two.

Each active polynomial parametric gradient is bounded on its cell, and
the bounded geometry derivatives have bounded cofactors. The physical
stiffness density, including the volume measure, is thus bounded by a
constant times 1/(s+t) near each rail, uniformly along its finite length.
This function is integrable over the two transverse coordinates. The same
bound applies to every pair of active field functions through
Cauchy–Schwarz. This is an admissibility argument for the volume bilinear
form. It provides no pointwise stress accuracy at a singular rail.

Named tests cover the original sharp and filleted native pockets. Generated
exact triangular maps with Jacobian 2(u+v) exercise chart reflections, cyclic
axis permutations, translations and uniform scalings. Negative examples
include a double zero, an isolated vertex and a folded region.

## Reception

Run `cargo test --locked --offline --lib mechanical_job::polynomial::space::`.
All five tests passed, including 50 generated simple-rail maps and 50 generated
two-parent stocks whose interface ends strictly inside a native knot span.
These stocks exercise oriented partial sides, translations, coordinate
permutations, rescalings and varying height ratios. Each produced three
temporary cells and 63 scalar DOFs while preserving both parents. Budget
exhaustion, inconsistent traces, incomplete interface cover and the named
Jacobian near misses were refused. On the sharp and filleted native
histories the same preparation yielded respectively 9 and 13 cells, 4 and
8 simple singular rails, and 123 and 171 scalar DOFs.
