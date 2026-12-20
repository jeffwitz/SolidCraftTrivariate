# Locked edge-graded FEM and stations for the axial degree comparison

Claim / C5, after `e431800e`. Independent whole-solid FEM first. No
change of the old L4/L5 or fitted verdicts, the immersed controls, the
article, the source geometry, load coincidence or empirical cutoffs.
The original 1,632 points and all results through #256 are exposed.
Commit the reference procedure before opening new end groups. The
following [fitted experiment](cubic-axial-protocol.md) is frozen now as
well: no fit choices in response to the new FEM results.

## Locations

Retain all old sites. Reserve a second disjoint panel on all 34 original
oriented footprint arcs. Use parameter fractions .119, .337, .571, .903;
positive distances .38 and .79 mm in each of the same three lip/wall
quadrants (inside/back, outside/back, outside/front). Inside, add six
layer stations .71 mm inward at depths 2.73, 3.37, 5.63, 6.33, 7.58 and
7.91 mm. Same band/end split as #256. New panel primary, end groups
and A held out of design and debug. No deletion, clipping to an element,
shock smoothing or replacement. L4/L5 new readback as well as old;
require recovery of the original old tensor and displacement within
1e-8 absolute. All new references use the exact same physical points.

## Budgeted mesh sequence, fixed **before** mesh generation

Gmsh on the locked `opening-bevel-fit/native.step` only. In mm, d =
3-D distance to the 34-arc floor wire (129 samples including endpoints
per arc for sizing only), a = distance to its extrusion through the
material, extruded from the floor to the back. The sampling is not a
geometry approximation used in the solve. Use the minimum of:

* the verified L4 opening + background sizing (`opening_size(.38,3.55)`);
* h + .31 d, at the whole re-entrant edge;
* .55 + 2 h + .38 a, along the rear sweep.

Use the historical single-thread import, HXT, quadratic geometry and
Bernstein-Jacobian screen/repair, same group classification as G.
Predetermine the pair by **geometry and cost only**, never by a solved
field. Try h = .07, .09, .12, .16, .21, .27 mm in ascending order until
the finest eligible one is found. Choose as coarse the first eligible
entry at least 1.45 times its h (continue the list with .34 and .42
for the coarse candidate only). Require ≤360,000 quadratic mesh nodes,
strict point ownership, volume and loaded area each within 0.01% of
J3-R, nonempty support and top, and a strictly larger tetrahedron count
on the fine level. Reject a linear inversion or unrepaired curvature,
keep every refusal. No load solution until the two shapes and both
reader paths are committed. If no pair, stop. Record sizes of the
owning tetrahedra (straight corner diameters) to check actual grading.

N0 coarse and N1 fine: **independent of the fitted solution**. NGSolve
continuous second-order displacement, full mesh, no local p bias. Same
P/U, E=70,000 MPa, ν=.33, clamp, free slip under the exact prescribed
travel, SPD solve and work/force/trace checks as #256 and the G controls.
Free components ≤1.1M, peak RSS ≤15 GiB per solve. No relaxation for an
oversize solve. Require force balance, work and free relative residual
and top error below 1e-8, strict inverse with positive barycentric margin
>1e-10 and position discrepancy <1e-6 mm. Archive all point tensors and
displacements, run records, STEP, mesh and solution digests. Check P
energy and absolute U reaction within .5% between N0/N1 and vs L5.
No claim of quadrature or continuum certification.

## Resolution verdict

On **each** panel use eight groups × two loads. Report pooled relative
Euclidean differences of the raw tensor, von Mises and displacement
(L4/L5 vs L5, N0/N1 vs N1, and L5 vs N1). A group with tensor spread
above 5% is unresolved for that pair. Need increased number of resolved
groups **and** reduced median tensor spread per panel for a stronger
local control. Do not equate agreement of two graded meshes with a
continuum bound, or small changes of the fitted field with superiority.
Show all groups, even if the new pair loses the previous agreement.
If any unresolved, stop short of ranking or peak/fatigue claims. Do not
remesh to rescue a score. A separately frozen nonhierarchical comparison
may still run on the admitted pair with unresolved groups marked.
