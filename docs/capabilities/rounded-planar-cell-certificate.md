# Capability · Rounded planar orientation and boundary certificates

## Admitted class

The local map check admits one rational tensor-product Bezier patch with
positive homogeneous weights, integer homogeneous controls, and a planar
image. Its current entry point accepts `[X, Y, W]` controls.

The rounding helper admits rational Bezier arcs of degree one through five.
It preserves degree, parameterization and positive rational weights. A
circular arc may additionally be checked against a positive rational radius
and center. The region-boundary check admits one counterclockwise outer loop
and zero or more clockwise holes, all represented as closed chains of
positive-weight rational Bezier spans. Holes must be disjoint, strictly
inside the outer loop, and not nested.

## Exact local orientation

The patch verifier computes the planar Jacobian numerator with the shared
integer planar-net operations and certifies positivity by exact midpoint
subdivision of its Bernstein net. It proves only that this rational map has a
strictly positive Jacobian over the complete closed patch. The proof has fixed
node and depth budgets; malformed nets, nonpositive corners and exhausted
budgets never produce a certificate.

## Relative rounding and curve deviation

`relative_dyadic_grid` chooses a power-of-two step no greater than one eighth
of `ROUNDED_PLANAR_RELATIVE * local_size`. The named tolerance is exactly
`10^-6`. Each Euclidean control coordinate is rounded to the nearest grid
point, with ties to even; positive homogeneous weights stay unchanged. Each
control therefore moves by at most `step / sqrt(2)`. Because the rational
Bernstein basis has nonnegative coefficients summing to one and the weights
are preserved, the same parameter value on the rounded and source curves
moves by less than `step`. The returned upper bound is exact and no greater
than the approved local budget.

For a candidate circular arc with homogeneous coordinates `(X,Y,W)`, the
radial residual is

`F = (X-cx*W)^2 + (Y-cy*W)^2 - r^2*W^2`.

If `M` is the largest absolute Bernstein coefficient of `F` and `w_min` is
the smallest positive Bernstein weight, then the radial deviation is bounded
by `M / (r * w_min^2)`. This follows from the Bernstein convex-hull bound,
`W(t) >= w_min`, and
`|rho-r| = |rho^2-r^2|/(rho+r) <= |F|/(r*W^2)`. Both endpoint movements are
also returned as exact squared distances and checked against the local
budget. The parameterwise bound prevents a radial-only certificate from
mistaking a different angular traversal for the intended arc.

The helper rounds a control net and returns its certificate; it does not
select a layout, serialize a body, or change SolidCraft/FieldCraft defaults.

Before a region proof, every span must have at least two positive-weight
controls, and each span endpoint must be exactly projectively equal to the
next span's start, including the closing joint. The check is read-only: it
does not repair a gap or change a homogeneous gauge. Any missing, displaced,
or one-grid-step endpoint refuses before the topology proof.

`round_and_certify_region` certifies the rounded candidate. A source opening
smaller than the allowed rounding movement can have its two endpoints round
to the same point and then be closed in that candidate. This is not a source
topology certificate below the rounding budget. Callers that need to preserve
such openings must validate the source boundary before rounding; the direct
`certify_region_boundaries` entry point refuses an open chain.

For circular arcs, the radial Bernstein residual is evaluated on an exact
midpoint subdivision of a proof copy. Further bisection is used when a leaf
bound exceeds the allowed deviation. The geometry is not split or modified;
the returned bound is the maximum over accepted proof leaves. Exhausting the
named proof depth or node budget is indeterminate and never certifies the arc.

## Boundary simplicity and material nesting

The region certificate reuses `curved_skeleton::certify_separation`, which
subdivides only a proof copy of the input spans. Its exact positive-weight
control-hull and endpoint-polygon homotopy checks establish that every loop is
simple, the loops are pairwise disjoint, and each hole is inside the outer
loop. Exact endpoint-polygon orientation is checked on the refined proof copy,
so a valid two-span curved loop is not rejected because its original endpoint
polygon has zero area. A crossing, self-crossing loop, outside hole, nested hole, repeated traversal,
touching boundary or unresolved proof budget is refused.

This establishes a planar boundary set. It does not check incidence between
rounded patches and those loops, exact equality of shared block faces, or
coverage of an assembled block complex. Do not claim a complete body's
non-overlap from these component certificates alone. The block-degree or
winding proof must be composed with shared-face incidence before a body can
be called globally certified.

## Qualification

The tests cover 50 generated rational rounded regions with zero to two holes,
quarter-turns, translations and scale changes; exact circular arcs at scales
`10^-6` and `10^6`; and crossing, outside-hole, figure-eight, repeated-loop,
nonpositive-patch and close-clearance cases. Open outer contours and holes,
displaced span endpoints, one-grid-step gaps and a broad rational circular arc
are explicit controls. Six rational arc patches from public histories remain
in the local orientation verifier tests. Sampling is not used as a certificate.
