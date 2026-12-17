# Exact divider cancellation on mixed sweeps

**Experimental capability.** After [native section certification](mixed-physical.md)
construct a temporary positive rectangular cover for quadrature only. The
original plan, geometry, control nets, joins, probes, frame, physical masks
and job remain unchanged. No homogeneous curve is fitted or approximated here.

* Input is the private Rust stream of disjoint sections in a common right-handed
  frame. In one slab a transverse ordinate is the ordered tuple of rational
  cubic Bernstein coefficients. In a circular band the coordinate is affine
  in 1 − cos θ and its pair of endpoint values uniquely determines it.
  Require a common height interval or a common cubic sweep, and match the
  full tuples exactly. A whole oriented interval has positive width in its
  interior if its differences are nonnegative and at least one is positive.
* Form chains of intervals with the same other span. Concatenate only
  exactly touching endpoints. For partial joins try sweeping in both
  transverse directions. Require all band limits to be ordered throughout
  the interval by their coefficients. In each open band merge the active
  intervals, then continue unchanged spans across consecutive bands.
  This partitions the same disjoint union up to zero-measure sides. Keep
  a smaller cover only. For undecided band order or more than 256 remaining
  boxes per group keep whole-side merges only, bounding auxiliary work.
* The current single material and flat top traction permit one group.
  The low-level helper accepts separate opaque region tags on the rows.
  Distinct tags never merge. This is a geometric barrier test, not a
  multi-material solve. Refuse nonexact input and unproved interval order.
  Never infer incidence from coincident endpoints on a general body.
* The original inner rectangles and the enlarged ones can both prove
  containment. Take their Boolean union. Deposit the analytic moments once
  for each proven leaf and exclude it from section contributions. Keep the
  surface load independent. The numerical integration contract and its
  tolerances are unchanged. This union cannot recover topology inside a
  support. Always use the original cells for connectivity queries.

Use the [mixed example](mixed-physical.md#run) with --cancel-dividers.
The unchanged calculation without the flag is the control. The original
element count and new sweep and angular region counts describe different
partitions. Section stations count quadrature abscissae over all levels,
excluding separate flat load work. They are not DOFs or wall-clock time.

Test 50 generated curved partitions, axis permutations, scale and shift,
ten held-out partitions and the archived two-cut jobs. Include a moving
straight divider, an incomplete T, a narrow gap, different material
labels, a false endpoint match and a rounded band. See the
[frozen protocol](../results/mixed-section-dividers-protocol.md).
