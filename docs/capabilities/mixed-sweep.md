# Mixed spline construction from orthogonal cuts

**Capability · experimental modeler (Rust).** The input is a rectangular
stock sketch with one through removal and one blind or full-depth transverse profile
request. The optional last operation is a whole upper perimeter fillet.
The example consumes the section and typed edits of a native history.
The saved result body, face numbering and old partition play no part.
Only the empty box is built for stock and support verification. No change
to the native document, production constructor, host, or mechanical space.

## Domain and failures

Use the [synchronized projection and enclosure](transverse-profile-cut.md#crossing-mixed-nurbs-sweeps)
for two overlapping single-interval projections with two ordered graphs
each and point ends. Each coordinate of each fitted profile has a whole-span
bound of APPROX/2 on quantized inputs. This does not certify the motion of
an almost tangent intersection. Rational source curves can acquire polynomial
fits. All subsequent identities are exact on the **fitted** charts.

A blind floor must lie beyond the entire bore, strictly inside the
stock. For a through tool require distinct projection ends. Refuse flat end walls, unproved graph order or speed, bad attachments,
missing overlap, unresolved turns, unmatched station coverage, unsupported
edits, an unproved projection enclosure or basis identity, and insufficient clearance. A round requires the
local height to point up. Do not ignore a later operation. No B-rep fallback.

## How material is constructed

Work in the right-handed cutting frame (projection, height, normal depth).
At fixed projection, skip the backing for a through cut. For a blind cut
keep the full height behind the floor. In front, take
the product of the height intervals outside the lateral cut and the depth
intervals outside the through bore. Partition the backing along the two
height traces. Adjacent sections share rectangles or exact subrectangles.
The ordered disjoint rectangles must cover each other in both directions
at every station. The cut walls and floor bound the complementary voids.

A box uses degree (3,1,1). At a taper the two height graphs L and H agree
at s=0. On the triangle 0 ≤ r ≤ s ≤ 1 use

    (x(s), L(s) + r (H(s)-L(s))/s, depth).

The quotient is an exact quadratic. Its three Bernstein coefficients
3(H_i-L_i)/i for i=1,2,3 are positive, as are the sweep speed and depth
width. This proves positive orientation including at the apex. Reverse
both sweep and rail ordering at the other tip. The extracted net contains
ten triangular coefficients per depth end. The apex has one control per
end. The profile fits have nonzero projection speed even near physical
turns, so this statement does not extend to an ideal vertical tangent.

## Local cubic basis

The 2D cross section can consist of several disconnected areas of material.
A coefficient must not jump the gap just because the two areas have the
same coordinate along the sweep. The first prototype assigned independent
transverse-affine functions to each cell, then imposed physical first
derivatives by global elimination. Along a chain of straight intervals,
two adjacent affine functions with equal values and slopes are the same
line. Varying interval widths impose still more identities on their cubic
coefficients. The resulting signed basis could extend through most of the
model. Pivot ordering alone cannot add missing local degrees of freedom.

Use the actual sweep stations as simple interior knots, with four copies of
each extreme. Let B_i be a cubic B-spline along the physical projection x
in the orthonormal cutting frame. The construction verifies that the final
rational Bernstein controls of every cell, including the round, stay inside
its assigned x interval. Positive weights then give the same enclosure for
the entire cell. No background grid, inverse map or redivision is needed.

1. For each B_i collect the cells in its open support, at most **four**
   consecutive intervals. Traverse only positive-area material joins inside
   that set, including partial joins. Start one group per connected component
   G. A connection outside this support cannot merge two groups.
2. Enclose each G by the transverse height and depth bounds of its control
   nets. Write a and b for the two affine coordinates normalized to those
   bounds, and L(t) = (1-t,t).
3. On G the four functions are B_i(x) L_j(a) L_k(b). Extend each by zero
   outside its component. There are four active groups and **16 candidate
   functions per cell**. The four control vectors of a group are the
   corners of its transverse rectangle at the Greville coordinate
   (t_{i+1}+t_{i+2}+t_{i+3})/3, transformed into the world frame.

Each factor is nonnegative. The transverse products sum to one and recover
physical height and depth separately in *each* component. The cubic basis
sums to one and reproduces x by linear precision. The constructor checks
these last two identities exactly in Bernstein coefficients. Thus the
initial combination reproduces the fitted solid everywhere. In the interior
of a cell the four cubic pieces are locally independent and the transverse
products span the bilinear polynomials for each piece. Every group meets an
open cell, so no additional dependency arises from the split.

### Continuity and representation

Two incident cells in the same interval use the very same groups. At an
interior station three groups are shared, since both sides are joined on
positive area. For those three functions the univariate values and first
two physical derivatives agree. The departing and arriving functions have
a triple zero. The constructor checks all these identities over rationals.
Multiplication by the same transverse factors preserves all mixed partials
through second order. This also covers overlaps smaller than a full side
and the joins of the triangular prisms. The spatial spline functions are
C² across regular internal faces. No external sharp edge has been rounded
by the choice of basis. A point or edge contact alone is not a face join.

The exact reference chart, including its rational round, is part of the
representation. The basis is a factored pullback of local functions in
physical coordinates onto these charts. A cubic in x need not be cubic in
a chart parameter. The reference CSV and VTU keep the compact original
Bézier degrees. They do not encode the control functions or an edited net.
This is a geometry deformation space inspired by
[Thomas et al.](https://doi.org/10.1016/j.cma.2022.115515). It is not a
general U-spline construction or a complete triquadratic analysis space.

Use `Atlas::shape` with tensor coordinates or genuine simplex coordinates
times depth. It returns sparse exact multipliers for a trial control change.
An edit must be validated separately before becoming design geometry.
The locality bound counts **intervals**, not millimeters. One interval can
be wide. The transverse dependence stays bilinear on each component, and
two branches still connected inside a support can share controls. The
contact rails of the upper round still need a separate analysis contract.


## Optional circular perimeter

Plan the clear top layer of thickness R and the four edge strips before
solving for the basis. Each strip has width greater than 2R. The back
strip ends at the blind floor. For a full-depth cut use the rear clear
skirt on surviving material only. The front strip stops short of the through bore.
For each horizontal coordinate let l or m be the square of the remaining
fraction of its edge strip, one on the exterior and zero beyond the strip.
For normalized top height t set

    w = 1 - t + t²/2
    D = R t²/(2w)
    inward offsets = (l D, m D)
    height above layer base = R t + (l + m - l m) (1-t) D.

This gives a quarter circle on each wall and the same radial inset at a
miter. Apply the offsets in the reference nets before computing the
transverse bounds. The active nets have degree (3,3,2)
and positive rational weights. Value and first derivatives agree with the
identity at the bottom, and the squared ramps have zero first derivative
on their inner edges. For fixed t the horizontal mappings increase strictly
since 2R/width < 1. At fixed physical horizontal coordinates the inverse
moves toward the exterior as t increases, increasing both ramps. Height
increases as a convex combination of linear and circular height with a
nondecreasing circular fraction. This proves coverage and injectivity.
The determinant vanishes on the top exterior contact rails. Analysis
admissibility is deferred. Integrate the inset rectangle area to obtain
the volume as a rational number plus a rational multiple of pi.

## Reproduce

Run from the root with a persistent Cargo target and output directory.
Use Python with NumPy and VTK for the optional high-order rendering file.

```sh
out="$HOME/solidcraft-artifacts/mixed-sweep"
mkdir -p "$out"
unzip -p docs/results/crossed-localization/inputs.zip feature.json > "$out/feature.json"
cargo run --locked --release --example mixed_sweep -- "$out/feature.json" > "$out/cells.csv"
python3 scripts/experiments/mixed_sweep_vtu.py "$out/cells.csv" "$out/Croisement.vtu" --integrate
cargo run --locked --release --example mixed_sweep -- "$out/feature.json" --jets |
    OPENBLAS_NUM_THREADS=1 python3 scripts/experiments/mixed_sweep_jets.py "$out/cells.csv"
cargo test --locked --release --test mixed_sweep -- --include-ignored
python3 tests/references/crossed_sweep_volume.py
```

The CSV contains exact local Euclidean coefficients and weights. The VTU
keeps Bézier hexahedra and wedges with binary64 coordinates. CellFamily
values 0, 1 and 2 identify ordinary boxes, prisms and rounded boxes.
The viewer receives independent nets. The optional diagnostic stream exports
the factored extraction and incidence windows for a second implementation.
It evaluates the rational geometry on both sides, checks orientation by
complex differentiation and differentiates the spline factors in physical
coordinates through second order at four interior points per join.
It normalizes positions by the largest bounding box length L. For derivative
order k, it divides the componentwise maximum difference by the greater of
L^(-k) and the largest absolute component on either side. A binary64
discrepancy of 1e-8 or greater fails this diagnostic. Symbolic identities
provide the proof over the regular open interfaces.

The tests cover the original pair of splines, changed depth, oversized
round, invalid frame, mismatched entry, equal-radius cylinders with an
analytic overlap, and 50 seeded diamond pairs with varying sizes, placement,
rotation and scale, each with and without a round. Independent cubature
of the exported nets is diagnostic. No stress or efficiency claim.

The rounded replay also checks the material connectivity of each group
and moves one control of a largest support by 0.1 mm. Its 49 incident cell
interiors respond. The other 400 cells have no entry for this control.
These counts are specific to this partition. The exact support bound
depends on the number of cells in four consecutive strips. The comparison
against the previous signed space at `85ee1fcf` uses identical reference
nets. The wider median support and extra controls are a cost of replacing
that space. This is not a change of basis inside the original span.
