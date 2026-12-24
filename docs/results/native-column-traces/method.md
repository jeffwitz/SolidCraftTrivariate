# What the joint enforces

This offline study uses the actual quantized trivariate controls, knot
vectors and declared oriented subfaces from PR 335. The admissible axes
have positive clamped C0 Bernstein spans of degree one or two in plane
and affine extrusion in the third direction. Check extrusion at every
axial knot, including internal knots. There are two heights with a common
bottom plane. The field has an analysis break at the height change. The
taller CAD volumes stay intact. The method does not handle arbitrary
3D interfaces, trimmed faces or unknown orientation.

## Why simple nodal identification is insufficient

Two restrictions can give the same physical edge X/W with different
homogeneous gauges. Equality at three nodes alone then says nothing about
the difference of the two rational displacement interpolants in between.
For Q2 numerators, a nonconstant ratio of denominators precludes inclusion
of the full local rational space of the same degree. A break strictly
inside the opposite element can also prevent one-way restriction. In
[the trace table](base/traces.csv), `gauges` counts interfaces with a
nonconstant ratio on some common piece. `breaks` counts failures of
the one-way whole-element nested partition test. `raw_miss` is the union.
A failed sufficient nesting test does not rule out more general coupling.

## Strong space used in the solve

1. Restrict each planar element and its axial overlap using the saved
   parent coordinates. Work with exact fractions and the declared swap
   and flip rules. Reject unsupported swaps or axial flips. Partition the
   trace at the union of both edge grids in the declared orientation.
   This introduces trace nodes only, with no new cut across the parent.
2. On each common interval choose the first side's restricted positive
   denominator D. Use one scalar degree of freedom at each endpoint and
   the midpoint, with basis L_i(t) D(t_i)/D(t), where L denotes quadratic
   nodal polynomials. Both sides use exactly these coefficients in their
   own orientation. Check equality of the physical maps by cross
   multiplication at five distinct rational points. The resulting
   numerator has degree at most four, so the identity holds everywhere.
   The same argument applies to the common basis and its reproduction
   of x and y. Positivity follows by restriction of positive-weight
   Bernstein data. Use the same quadratic axial basis over physical
   height on the common portion. These tensor products give equality
   for every vector of adjacent field coefficients on the entire subface.
3. Identify endpoint classes through the incident sides and reject
   disagreement or an unjoined coincident node. Parameter keys belong
   to a parent. Physical coordinates check the joins and never create
   them. Each side must have a gap-free nonoverlapping partition. In
   this profile all joints start at the common bottom. The upper exposed
   portion of the taller face carries independent axial values.
4. Retain one center value in each planar element. Form its ordinary
   rational tensor Q2 interpolant R using the new boundary field evaluated
   at its original nodes. For each side add the difference between
   its new trace and R restricted to that side, multiplied by the
   transverse endpoint polynomial L_0 or L_2. This equals one on that
   side, zero on the opposite side and zero at the center. Differences
   vanish at both end corners, so perpendicular corrections leave the
   prescribed trace intact. This is a linear lift of shared unknowns,
   with no weak terms or cyclic interpolation equations. It changes the
   displacement space. It does not repair the raw Q2 basis.
5. The corrected basis is nodal at every trace node and every center,
   proving independence after identification. Affine data reproduce
   exactly because each trace reproduces the physical coordinates and
   the rational tensor basis contains the element geometry. The lift
   vanishes for these data. Tensoring with axial Q2 preserves these
   properties. At the height plane use the same planar nodes on the
   taller footprint. Clamp all nodes on the flat x=0 wall. The other
   walls remain unconstrained.

The planar field is continuous and piecewise rational with positive
denominators on compact pieces. With the regular geometry certificates
of these bodies its physical gradients are square integrable. Quadrature
is split at trace marks for integration only. The order comparison tests
work sensitivity. It cannot certify every stress.

## Locality and diagnostics

The one-cell perturbation quarters one planar field element on a height
change. Compare the partitions and normalized trace weights on unchanged
elements. Require exactly three extra elements and no change beyond the
original face neighbors. `depth` measures graph distance to the farthest
changed element. `affected` names the corresponding original parents.
It is not a bound for repeated refinement or an elasticity solution's
physical range. The larger load follow-up has a separate marking rule.

The exact checks precede a floating-point implementation check on all
sides and centers, including all independent basis columns. Five damaged
variants test reversed orientation, a zero weight, a missing interface,
a duplicate interface and wrong axial overlap. The signed stiffness and
reaction checks use the assembled system before and after the clamp.
A separate inverse geometry evaluation recovers fields at the fixed
physical FEM probe points.
