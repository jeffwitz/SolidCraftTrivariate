# Secondary treatment of a convex perimeter-fillet mitre

The reported two host picks (78 and 82 in the captured presentation of feature
3) are one physical edge. Both spans have the same pair of distinct treatment
lineages, generated from the cap and two adjacent stock walls. In world
coordinates the edge runs from (40,0,10) through (39.2,0.8,11.6) to
(38,2,12) mm. The prior 2 mm blends are cylinders with perpendicular axes.
The host picks and their incident faces have been verified; the unresolved
operation is constructing the new solid. Picking only one span does not
resolve it.

## Reference geometry for a constant-radius fillet

Use local axes parallel to the two horizontal cylinder normals at the lower
end and vertical upwards, with their common centre at the origin. Write
R for the existing radius. At angle theta from the lower end to the top,
c = cos(theta), s = sin(theta). The two outward normals are n1=(c,0,s)
and n2=(0,c,s). For a requested radius 0 < r < R, the internal rolling
sphere has centre C=(R-r)(c,c,s). Its two contacts are C+r*n1 and C+r*n2.
Both lie on the respective original cylinders: for the first contact,
x^2+z^2=R^2, and for the second, y^2+z^2=R^2. The spine tangent is
proportional to (-s,-s,c) and is orthogonal to both normals. The shorter
circular arc in its normal plane gives the intervening profile.

At the top the two contact points coincide. At the lower end the profile
is still a quarter-circle of radius r and meets the continuation of the
sharp vertical stock edge. Keeping that vertical edge sharp therefore
requires a termination (for example a planar stop face); continuing the
fillet down the vertical gives a different material domain. A smooth fade
to zero would instead change the constant-radius specification. For r=R
the spine collapses and requires a separate corner construction. These are
reference equations, not a certified volume or a specification for chamfers.

## Decision and next implementation step

The earlier W/F/R approval concerns a vertical pocket edge ending on its
floor. For this exterior junction, propose a bounded first witness: a
constant radius smaller than R, a planar stop through the lower end normal
to the vertical, and contact collapse at the upper end. The vertical edge
below the stop stays sharp. Confirm the desired end condition before
adopting a production layout under Q12. The witness must preserve the
external traces of its neighbourhood, prove material coverage and interior
orientation, and retain the independent opening treatments on replay.
