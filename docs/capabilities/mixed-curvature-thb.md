# Curvature-first THB on mixed sections

Experimental option of [mixed physical mechanics](mixed-physical.md).
Start from a certified partial or strip stream with the existing homogeneous
job, a positive box and an exposed concave graph of height over the common
sweep axis. Keep the sections immutable. Both the straight extrusion and
the rounded end are integrated. The refinement targets the lateral cavity
walls swept in the depth direction. A through wall parallel to the clamp
normal or a convex collar alone gives no such marker.

Group coincident graph traces on each slab by their exact Bernstein rows.
Cancel opposing depth intervals, including partial overlaps. Require
consistent order of their endpoint graphs and simple incidence. Different
traces do not cancel by proximity. Sample the signed curvature from the
first two derivatives, relative to the outward normal. Ignore straight
pieces and convex bending for marking. Keep the physical frame of the
constructor. Split the two transverse directions, close clamp pairs and
use the existing truncated Q2 extraction, 0.001 support extension, load
and solve. An optional single coarse solve reweights the geometric marks
by the sampled traction defect on these same free walls. This localized
quantity is a placement heuristic, not a global error bound.

Use the mixed section primitive rule on active rows, with no dense
five-dimensional power table. Keep the original sweep clipping, angular
integration, volume and fill checks. The budget limits the hierarchy before
assembly. Refuse missing bends, inconsistent sections, bad dimensions,
excessive workspace, insufficient budget, failed support extension, load
or equilibrium checks. Do not select a different solver or atlas.
The previous uniform and central-band modes remain available.

Exercise at least 50 seeded curved sweeps, including translations,
axis permutations and scale changes. Check analytic curvatures, unchanged
inputs, partition invariance across partial joins, volume, area, clamp,
reaction, scale and independent field evaluation. Include near misses and
a separate pointwise comparison on the known cut. Sharp edges, arbitrary
three-dimensional surfaces, complete equilibrium estimation on the mixed
boundary, global U-spline fields and automatic desktop selection stay
outside this option.
