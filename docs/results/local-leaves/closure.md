# Why the corner completion stops

## Scope

Start with a finite, audited planar decomposition into positively
oriented bilinear quadrilaterals with equal positive weights per patch,
straight edges with affine parameters, and a rectangular parameter
partition on each patch. Every internal edge must be fully covered
by opposite neighbours. Exterior edges are wholly free. The argument
concerns nesting of contacts, not the conditioning of the field space.

Call a positive overlap a crossing if neither participating edge lies
entirely in the other. Activate one leaf per crossing, taking the union
of the selections. Collect all requests before making any cuts. On
every side of each active leaf request every interior endpoint of the
original contacts. On an active-active contact also request its midpoint
on both sides. Write B, R, T, L for the four sets in local coordinates.

## A finite partition

Use a unit square for each active leaf. Take a equal to the minimum
of 1/3 and half the distances of all B or T requests to either end.
Set b = 1 − a. Define c and d the same way using L and R.
All horizontal requests lie strictly between a and b. The analogous
vertical interval is (c,d). Partition the leaf into five rectangles.

| Region | Horizontal | Vertical | Interior cuts |
|---|---|---|---|
| Centre | [a,b] | [c,d] | B ∪ T in x and L ∪ R in y |
| Bottom | [a,1] | [0,c] | B in x |
| Right | [b,1] | [c,1] | R in y |
| Top | [0,b] | [d,1] | T in x |
| Left | [0,a] | [0,d] | L in y |

The rectangles cover the square with disjoint interiors. Along the
centre the finer partition contains all cuts of the facing strip.
Each strip end touches just one extremal interval of its neighbour,
since all requested cuts are strictly inside the centre projection.
Thus every positive interior overlap contains a whole child edge.

On the outer boundary each side gains one extra cut near its first
end in counterclockwise order. Inactive-inactive contacts were nested
already. Against an inactive leaf the active edge includes every
original contact endpoint, so every resulting segment lies inside
the inactive edge. Between two active leaves the original overlap
endpoints and midpoint are common. An extra cut can enter that overlap
only if its first end is on the overlap, since it precedes the first
request. Facing edges traverse in opposite directions, so the two
possible extra cuts lie in opposite halves. Each half has at most one
additional cut and remains nested. This exhausts the contacts.

Each active leaf produces
`(1 + |B ∪ T|)(1 + |L ∪ R|) + 4 + |B| + |R| + |T| + |L|`
children. This depends on local valence. No other leaf changes during
this completion. The hybrid first tries a single cheap strip pass and
then completes the remaining crossings on the resulting partition.
It can involve new neighbours on that second pass. At most two
modifying passes suffice within the stated class. A resource cap,
invalid coverage or inconsistent extraction refuses the run.

## Checks and limitations

[Implementation](../../../scripts/experiments/strong_fem/leaf_closure.py)
and [checks](../../../scripts/experiments/strong_fem/leaf_geometry.py)
use exact rational cuts and geometric restrictions. The bilinear
Jacobian determinant is affine, so positivity at four corners suffices.
Sweep every parameter slab for gaps and overlaps. Check free boundary
coverage both ways and full containment on every contact. The unchanged
Plane elimination checks the constraint rows exactly and tests affine
reproduction numerically. A common thickness space extends this C⁰
equality across each extruded face.

[One explicit corner and 100 seeded layouts](corners.csv) passed,
including 87 layouts with a leaf involved in crossings along both
axes. Local axes rotate and the geometry translates and rescales.
Maximum observed values follow.

| Method | Modifying passes | Added cells | Extraction row width |
|---|---:|---:|---:|
| Repeated strip | 5 | 22 | 18 |
| Direct completion | 1 | 51 | 13 |
| Hybrid | 2 | 53 | 15 |

Trial 7 also takes six rounds including the final no-op in the supplied
strip implementation. Two strip passes alone are insufficient. The
18 supplied trial records lack a complete regenerating driver. The
seeded corner series is separate.

All corrected strip solves in this study stopped after one pass and
therefore coincide with the hybrid on those inputs. Direct completion
on M5 gives 185,325 free unknowns and width 10 instead of 180,621 and
width 5, with a 4.653% opening gap either way. On M at 2 mm the
respective gaps are 7.392% and 7.391%. The second stage after a strip
has only geometric and extraction tests here. There is no lower bound
on cell quality or universal bound on extraction width in this argument.

The supplied corpus diagnostic ran separately on a copy of the
25-part corpus. Its [output](corpus-closure.json) covers 22 available
routes. It reports finite closure on 21, including 11 with glued pieces,
and skips side_opening because a cell lacks a certified body. Three
parts are absent from this input. This diagnostic uses reconstructed
fractions and does not qualify exact multi-level joins or mechanics.
