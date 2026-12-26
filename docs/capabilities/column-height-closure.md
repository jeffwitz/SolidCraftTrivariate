# Capability · Local closure of column height grids

Offline command for a new output file

```sh
cargo run --profile iter --example column_height_closure -- in.body.json out.body.json
```

Input is a previously audited column extrusion. Require vertical walls,
unswapped parameter directions, increasing affine height, linear axial
degree with simple interior knots, planar degrees at most two, and
constant homogeneous XYW down each control row. Reject unsupported
parameterizations, mismatched physical height ranges and storage overflow.
Keep exact and bounded provenance outside the file, with the original
construction record. The example never replaces an existing output.

## Trace screen

On each oriented common wall, prove proportional weight functions with
one ratio on every span of the common contour subdivision. The height
direction has constant weights. Test knot multiset inclusion after degree
elevation to Q2, including both ends on the finer side. One side must be
finer in **both** parameters. Count a reversal of the finer side separately
even when each direction alone passes. The between-column breakdown uses
the existing column ID prefix, for reporting only.

## Closure

Skip walls with a weight mismatch or incomparable contour grids. For the
others, restrict the union of current physical height knots to the shared
interval, add its ends, and insert the missing levels on the side required
by the contour. When both sides qualify, choose the one missing fewer
levels, breaking ties in interface order. Repeat to a fixed point. Each
successful update adds a mark from the finite set of original elevations
and region ends. Marks propagate through shared intervals only. This is a
deterministic local choice without a global cost guarantee.

Insert exact native knots on a copy. Validate structure and interface
orientation again and require every eligible wall to pass the screen.
The image and regularity of each parametrization are preserved by knot
insertion. Element distortion and integration have no new qualification.
The reported blocked count includes unresolved contour and weight defects.
Zero does not prove a global constraint system, quadrature or a solve.

The seeded test uses 50 translated, quarter-turned and rescaled extrusions,
introduces nonnested axial knots and checks closure, idempotence and analytic
volume. Also check the public decimal example, swapped axes and a distorted
height row. Keep this experiment outside the default planning and solve paths.
