# Capability · Exact orientation certificate for rounded planar cells

## Admitted class

One rational tensor-product Bezier patch with positive homogeneous weights,
integer homogeneous controls, and a planar image. The current kernel entry
point accepts the section degrees and controls `[X, Y, Z, W]`; `Z` is zero.
The controls are the rounded candidate being certified, not the floating
proposal and not the original ideal contour.

This capability verifies one patch. It does not construct a layout, round a
control, or serialize a body.

## Inputs and result

The verifier computes the exact planar Jacobian numerator from the shared
integer planar-net operations. It uses exact midpoint subdivision of its
Bernstein net. A successful result contains the number of positive leaves and
the maximum subdivision depth. Its claim is only that the rational map has a
strictly positive Jacobian on the full closed patch.

The proof is budgeted. A malformed net is `InvalidNet`, a certified
nonpositive corner is `NonPositive`, and exhausted node or depth budget is
`BudgetExceeded`. The latter two never produce a certificate.

## Tolerance and exactness

The verifier has no geometric tolerance. It proves the rounded integer net
exactly. A future proposer must separately prove the full deviation from the
ideal section, including endpoint and tangency changes, against the owner
limit of `10⁻⁶` times the affected section's local size. Sampling is not a
deviation proof.

## Proposer status

The Python prototype in the supplied archive is not a production proposer.
It uses an absolute `2⁻²⁴ mm` coordinate lattice and absolute point-merge
bins. A rescaled replay at `10⁻⁶` of the original size failed with a NaN
before certification, while the `10⁶` replay passed. Its reported 80-part
result is not reproducible from this archive: only six histories are included.
The Rust verifier is not connected to that prototype or to either CAD host.

## Regularity and limits

This is a local strict-Jacobian certificate, not a global injectivity proof.
It does not prove that the patch boundary is simple, that two contours do not
cross, that disjoint contours are not nested, or that different blocks do not
overlap. It also says nothing about IGA field-space admissibility or solver
accuracy. A complete body must keep these statuses separate and must not be
labelled certified from this patch result alone.

## Qualification

The verifier has a seeded generator for 50 positive rational patches. Each
case is exercised under translation, quarter-turn rotations, parameter-axis
permutation with orientation-preserving coordinate permutation, and uniform
integer rescaling. Near misses include an interior fold with positive outer
corner Jacobians, a zero-Jacobian boundary point, reversed orientation,
invalid weights, and an exhausted proof budget.

The supplied `Arrondir_puis_certifier.zip` has six public SolidCraft
histories. It does not contain the 80 histories referenced by its README, so
the external 80-part claim cannot be replayed from this package.
