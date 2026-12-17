# Local spline strips on the unclosed design partition

Experimental, derived Rust geometry for the [direct mixed
sweep](direct-uspline.md). Begin with the two orthogonal removals from
the typed operations, with an optional upper perimeter round. Keep
the station windows and the original source and orientation of every
cell. Work in the projection frame of the **new** direct plan.

## Construction and checks

* For a polynomial tensor piece write each of the four transverse
  corners as three cubic polynomials of the sweep parameter. Convert
  each to powers over the rationals. The largest nonzero power among
  the twelve components gives the least common sweep degree p for
  these coordinates and this parameterization. Convert back to degree p.
  The other two directions remain linear.
* Chain two pieces only through a complete station face and at equal
  degree. A partial join, degree change, simplex or rational round ends
  the run. The two transverse directions are the same oriented axes in
  each piece of the direct construction. No closure across T junctions.
* Starting with a unit interval, multiply the next interval width by
  the ratio of the incoming and outgoing sweep speeds. Speeds are taken
  in each local parameter. Their common degree cancels. This makes the
  projected first derivative continuous. Keep all four corners together
  for the other components. Begin with a C⁰ spline and remove each
  occurrence of each internal knot only when exact reinsertion recovers
  every coordinate. A failed removal retains that multiplicity.
* Each strip uses ordinary clamped B-splines with two transverse linear
  factors. For a surviving interior knot of multiplicity m the basis has
  continuity p−m. An absent knot is inside a polynomial piece. Preserve
  every original interval as a provenance window even there. The exact
  knot insertion identities preserve nonnegative extraction and unity.
  The clamped tensor basis is independent on its strip. There is no
  global basis or derivative constraint across separate runs.
* Verify every restored cubic control, including interior handles, by
  insertion and degree elevation. Reuse an old strip only after the
  same exact verification on all current cells. A hash locates
  candidates and confers no geometric authority. Regenerate membership
  and provenance from the new plan. Full direct planning, degree
  detection and verification still run after an edit.

Refuse an insufficient cell budget, invalid lattice, invalid weight,
branching whole station, inconsistent trace, failed insertion or
reconstruction. The original plan remains usable. The geometric bound
applies to the original sketch fits. The derived strips introduce zero
extra error on those fits. All orientation, coverage and declared
singularities are inherited through exact equality on each original
window and a positive affine rescaling. No inference of integrability
for a fitted displacement space follows.

## Use

Call `Plan::local_strips(budget, previous)` on a fresh direct plan.
The result holds the compact polynomial runs with local coordinates.
It refers to the plan for the original prism and rational charts.
`LocalStrips::restore` gives the world nets in original cell order.
For the [physical driver](mixed-physical.md#run) select `--route strips`
or supply `--strips` to the Rust mixed_moments example. Integration
consumes the restored rails. This is a verification route. It adds
work to the direct section path.

See the [generated controls and two-cut comparison](../results/mixed-local-strips.md).
The [compatible cubic construction](mixed-compatible-lines.md) remains
the separate option for a standalone net. A set of local strips on a
partial atlas does not establish a global U-spline on the same cells.
