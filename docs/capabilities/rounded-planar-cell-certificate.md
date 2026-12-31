# Capability · Exact orientation certificate for rounded planar cells

## Admitted class

One rational tensor-product Bezier patch with positive homogeneous weights,
integer homogeneous controls, and a planar image. The current kernel entry
point accepts the section degrees and controls `[X, Y, W]`.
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

The Python prototype is not a production proposer. It uses an absolute
`2⁻²⁴ mm` coordinate lattice and absolute point-merge bins. A rescaled replay
at `10⁻⁶` of the original size failed with a NaN before certification, while
the `10⁶` replay passed. The owner-held 80-part corpus remains reserved for
independent review. Six public history-derived arc patches are kept as
reproducible Rust test inputs. The Rust verifier is not connected to the
floating-point proposer or to either CAD host.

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
integer rescaling. Six additional positive tests use rational arc-bearing
patches extracted from public histories with their homogeneous weights. Near
misses include an interior fold with positive outer corner Jacobians, a
zero-Jacobian boundary point, reversed orientation, invalid weights, and an
exhausted proof budget.
