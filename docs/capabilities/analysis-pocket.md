# Planar pocket bottom on a swept annulus (J2b, offline)

`analysis_pocket::plan(&request, &floor)` uses the [J1 inputs](analysis-annulus.md)
in an oriented sketch frame. One removal from the top of straight stock,
one strictly interior planar bottom, no round or other operation. Supply
an axial count `L` for which `m = L floor / height` is an integer strictly
between 0 and L. The pocket must not silently become a through opening or
move onto a nearby layer. The caller owns any necessary protected stations;
there are no internal material interfaces or contacts in this admitted class.
Use `recipe_annulus --blind` for the diagnostic on integral-height base
recipes. It does not import fitted geometry or change a CAD solid.

## Topology before geometry

A quadrangulated disk requires even boundary cardinality: counting all
sides gives `4F=2E_internal+E_boundary`. Counting is necessary, not
sufficient. Search J1's ordered candidates with even `n ≥ 6` and the
**combined** budget `2nL + (3n/2)m`. Above the floor keep the J1 annulus.
Below it continue its inner wall as an exact **interior** interface. Add:

* one collar sector per wall sector, bounded on the inside by a straight
  segment of a smaller polygon;
* one bilinear physical quad for every pair of those segments. Its four
  vertices are the fan centre, the first side midpoint, their common
  polygon corner and the next side midpoint, in positive order. No edge
  collapses to the centre. This is a regular rational representation of a
  bilinear core, not a claim that the core itself needs physical curvature.

Use the mean of wall stations as in J1. Try inset factors `1/2,1/3,2/3`
in order, and each of two cyclic pairings at each factor. Shrink alternate
stations towards the centre to make the polygon corners; use exact side
midpoints between them. Consecutive corners must have positive cross
product about the centre. J1 winding and sector order imply each such
angular gap is less than π and these gaps turn exactly once. Consequently
the polygon is simple and the radial triangles partition it. Splitting
those triangles at their side midpoints and pairing the halves about each
corner gives the stated quads. Positive bilinear Jacobians on the closed
square ensure convexity, hence each quad covers its two halves exactly.

## Locus, regularity and interfaces

The collar uses J1's ruled interpolation and exact determinant and κ₂
proof. On its inner side store the straight line `B` as `(BW,W)` with
the wall gauge `W`; endpoint weights are one.

**Certify the entire glued disk, not just the individual cells.** The
combinatorial collar plus core is a disk. Its only boundary is the J1
opening, a simple positive loop. Across an interior edge the positive
Jacobians and identical traces put the two incident patches locally on
opposite sides. At an interior vertex, in cyclic order each incident
quadrant maps at first order to an oriented wedge of angle strictly
between zero and π (independent tangents, positive determinant). Shared
edge rays agree. Thus the closed fan turns by a positive integral multiple
of 2π. Its local degree is positive: on a sufficiently small link, each
patch is homotopic to its nonsingular linearization without hitting the
vertex image, and these homotopies agree on the shared rays. In particular
the map is open at **every** interior point, even at a non-four-valent
vertex. Off the image of the edges, all preimages have sign +1, so the
boundary degree gives one preimage inside the opening and zero outside.
Two distinct interior preimages on the skeleton would give overlapping
open image neighbourhoods, contradicting uniqueness off the finite union
of edge images. An interior point cannot map onto the wall either (its
open image would meet the outside). This proves injectivity and coverage,
including at the spokes and polygon corners, without assuming them from
volume agreement. Combine the filled disk and J1 annulus below the floor;
above it use only J1. The positive axial product gives the material domain.

For a core patch let d be the common side degree. Recover both incident
weight polynomials at degree d−1 exactly. Put their coefficients along
`u=1` and reversed `v=1` of a tensor gauge of degree `(d−1,d−1)` with
all other controls one. Corners are compatible, and all controls must be
positive. Multiply the homogeneous bilinear map by this gauge using the
shared tensor product. It cancels identically in physical coordinates, so
the closed-cell proof of the bilinear map with axial step `height/L`
applies unchanged. No rational fit and no use of `APPROX`.

`Mesh.annulus` retains the stock and removal identities and oriented
source intervals. `Mesh.disk` stores the chosen inset and phase. Collar i
matches wall i below the floor. Core k meets `i=phase+2k` on `u=1` and
`i+1` on reversed `v=1` (cyclic). `u=0` meets the next core's `v=0`.
Verify actual homogeneous nets on every interface. All top faces of the
added columns belong to the pocket floor; their lowermost faces belong to
the stock base. Credit only C⁰ on new vertical joins, analytic restrictions
on axial subdivisions. A centre of valence other than four is allowed,
not declared smooth. Geometry valid and maps regular for returned cases;
field admissibility untested. Refuse nonintegral layer placement, unproved
quality, unsupported edge degree/gauge, missing paired traces and budget
exhaustion. No partial body, changed sizing request or widened threshold.

[Protocol](../results/recipe-pocket-protocol.md). Engineering checks live
in `tests/analysis_annulus.rs` including 50 seeded transformed pockets.
