# Fitted wall collars on isolated sweep bands

**Capability · experimental.** [Construction](../../scripts/experiments/wall_collar/geometry.py) ·
[Band selection](../../scripts/experiments/wall_collar/bands.py) ·
[Field](../../scripts/experiments/wall_collar/collar_basis.py).
This addresses the [fitted ladder obstruction](../blockers/2026-12-18-fitted-refinement.md)
by rebuilding from the quantized **sketch**, not subdividing either fitted
atlas. It neither edits the CAD body nor qualifies the crossed part for a
solve. No host, solver default, format, tolerance or design-volume change.

![Evaluated sections, actual control-derived band planes and missing core](wall-collar.png)

The first pane shows **extents**, not material. The narrow orange strip
also excludes the top treatment. All other panes evaluate the cubic maps;
orange dots mark sketch joins, not projected extrema. No background grid.

## Admission and output

`geometry.build(entities, box, level=3, ratio=Fraction(1,8))` takes an ordered
clockwise loop of uniquely identified single clamped unit cubic spans
(integer homogeneous controls with equal positive weights per span), in a
strictly larger rectangular stock section in its local frame. Level 0–7
specifies equal dyadic restrictions of each input span. These are working
cells, not new design curves. The positive rational ratio selects the
collar scale relative to the minimum restricted control clearance. It is
**not a tolerance**. This is not a constant-distance offset. Placement is
in the supplied moving stock frame, including for rotated solids. A frame
change does not mean recomputing a world-axis bounding box.

Return the source id and rational parameter interval of every strip, with
five radial spline poles at each of its four angular handles. `net` yields
homogeneous tricubic controls in angular, radial and positive depth order.
`collar_basis.extraction` returns floating solver arrays for one band from
exact scalar extraction rows. Use distinct spaces for distinct bands.
Open or repeated loops, unsupported degrees/weights, insufficient clearance,
uncertain winding, unresolved rectangle corners, nonpositive depth and
uncertified maps refuse. No partial body, fallback or mutation on refusal.
No approximation or tolerance is used to accept geometry.

## Construction and validity

1. Take the average of restricted wall start points as a proposed centre.
   For each cubic require every control radius to have strictly negative
   planar cross product with every forward control difference. By Bernstein
   positivity the polar angle decreases strictly, including at the ends.
   Each span lies in an open half-plane through the centre (fix any one
   difference), so its chord has the same angular passage. Require exactly
   one downward crossing of the horizontal axis, counting half-open arcs.
   It is on the positive ray by orientation. This proves a simple radial
   graph. The test is sufficient, not necessary.
2. Take outward rotated unit-infinity-norm tangents at each station,
   averaging both directions at a corner. Smooth these directions with a
   periodic cubic B-spline, then multiply by the selected scale to give V.
   This smooths the interior directions **only**. The first layer is
   `C(u)+r V(u)`, 0 ≤ r ≤ 1, for the exact original restriction C.
   A projected extremum needs no new chart event or zero-speed rail.
3. Radially project nodes to the box and assign a distinct neighbour to
   each corner. Verify strict forward travel along each straight side.
   Adjacent handles on a side share the smaller chord speed. The box
   curve B thus traverses the rectangle exactly once. With radial poles
   `C, C+V/3, C+V, C+5V/3, B` and a simple central knot, the second layer
   extends the first with matching two derivatives and ends on the box.
4. Check **all** shared radial traces exactly, including wraparound. Use
   the shared integer determinant and Bernstein stratum test on every
   closed unit cube. Negative, inconclusive or singular maps refuse here;
   positive physical depth just multiplies this determinant. This regular
   class is narrower than CAD validity. Positivity alone is not a coverage
   proof. In section, the oriented cell boundaries cancel internally and
   have total winding one between the nested simple loops and zero
   elsewhere. Every regular preimage contributes +1. Adjacent cells lie
   on opposite sides of each interior edge by orientation. At a four-way
   vertex the four positive sectors each have angle below π and turn once.
   Thus the same one-sheet coverage extends over internal seams. The
   Cartesian depth interval preserves it. This proves coverage **within
   each band only**.

## Fitted displacement field

Keep the radial simple knot for every scalar column (C²). For each angular
join compare incoming and outgoing first differences exactly. For compatible
rows replace the common endpoint by the mean of the neighbouring handles
(C¹); otherwise share only the value. The first four radial poles are
checked as a group. The fifth is checked separately: a corner of the box
can release a derivative in the transition, but its basis function is
identically zero throughout the first layer. Original sketch kinks retain
both tangents. The regular map and the field have matching first derivatives
on admitted smooth contacts, hence matching physical gradients by the chain
rule. This does not impose zero jumps on the other contacts.

The extraction reproduces the geometry by construction and is nonnegative
with unit row sums. On each cell the four angular rows per active radial
pole are independent (endpoint either independent or contains a unique
neighbour handle); the radial restrictions have full rank, and depth is
ordinary cubic Bernstein. All active coefficients occur on at least one
such cell. For fixed admitted geometry, compactness and strict positivity
bound inverse Jacobians and fitted gradients, hence stiffness entries are
finite. No uniform conditioning bound, THB adaptivity or stress accuracy
claim. Changing the design level rebuilds V and B; this is **not** a nested
refinement study.

## Crossed-sketch integration and boundary of the result

`bands` consumes known subtractive sweeps in a common orthogonal stock
frame: a through opening in XY, an XZ side cut from minimum Y into +Y,
and a specified top reserve clear of both. It is not a host selection or
an audit of arbitrary operations. The replay reads the original loops
from the versioned feature, not the previous fitted atlas. Split Z in the
clear intervals below and above the side control hull. Build complete
through sections below and above these planes up to the reserve. In the
middle interval, stop the side band at the shallower of the blind end and
the minimum Y of the first four through radial poles. Require separation
from the through wall. Its local depth is −Y, giving a proper rotation.
The two cuts cannot remove material from the other's admitted band interior.

The three bands have disjoint interiors. **They are not glued.** Their
planar contacts need common traces or a verified nonmatching coupling.
The crossing core with the blind end and the top treatment still need a
partition, material and orientation checks, and admissible field coupling.
In particular the exact source wall must not silently be glued to a refit
from the old atlas. No global stiffness, FEM comparison or interface jump
verdict for the whole part follows from these checks. The old failed
controls and immersed reference stand.

## Reproduction from the repository root

Python with NumPy and SciPy; Matplotlib only for the figure:

```sh
cd scripts/experiments/wall_collar
export PYTHONPATH=../../:..:../wall_fem:../fitted_ladder
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 collar_replay.py
/usr/bin/python3 -m unittest -v test_collar test_ladder
MPLBACKEND=Agg /usr/bin/python3 draw.py
```

Tests exercise 50 generated unequal cubic profiles and transformed copies,
Green's theorem on the original curves versus cell quadrature, exact sketch
restriction, column jets and periodic closure, rank, refusal and nonmutation.
The named fixture also checks the position-only inversion of the archived
probes after construction. A seeded non-affine field tests stresses on both
sides, including negative controls at released joins. Each band separately
uses the fitted ladder assembler with unit axial compression, exact Poisson
displacements prescribed on its bottom and free lateral surfaces. This is
an affine patch test, **not the original clamped loading**. Numerical
assertions concern these tests only, not geometric acceptance.
