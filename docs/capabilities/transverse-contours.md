# Capability · Through removals crossing a height change

The opt-in [layered planner](layered-columns.md) consumes a sketch history
in its local frame. Start with one stock of height H. Add a polygonal
footprint from H to K, then remove a closed tool from zero to K. Preserve
this order, even when the removal ID sorts first. This interval extension
is local to the opt-in builder. Ordinary intake and stored features stay
unchanged.

## Two-event subset of the [general overlay](planar-overlay.md)

Both footprints must be certified simple and strictly inside the stock.
Orient each boundary from its certified chord homotopy. The level edges
are affine. The tool may use lines or rational quadratics, including
multiple spans in a single entity. Use the existing exact field on
quantized inputs and positive weights. Require two transverse intersections
on open level edges. They can lie on different edges. No circle centre,
axis alignment, rectangle or symmetry assumption enters the intersection.

For each edge, test the oriented distance numerator in Bernstein form.
A strict one-sided hull excludes intersection. Otherwise solve the
polynomial exactly and retain roots in the half-open source span whose
image lies on the finite edge. At a knot require crossing on both sides.
A repeated root, unresolved equation, vertex contact, coincident segment,
or unproved separation refuses atomically.
Irrational intersections require a separate joint approximation certificate.
There is no new numeric tolerance.

## Coverage and audit

At entry of the tool into the level the level boundary exits the tool.
Follow the surviving level path to the exit event. Complete it once with
the exterior tool path to form the union and once with the reversed
interior tool path to form the difference. Use exact Bézier restriction,
including oriented source clocks, and certify both new loops.

The stock outside the union occupies [0,H]. The difference occupies [0,K].
These interiors are disjoint and cover the Boolean material, with no plane
cut at H inside the taller region. On each shared edge compare both traces
with the ordered union of expected intervals. Preserve gaps made by the
tool and refuse duplicated coverage. The tool surfaces remain design walls.

Require P1 on both physical columns and the final native geometry and
closed-span regularity audits. No fallback on failure. Strong displacement
continuity, field integration and convergence on these assemblies are
unqualified. No host routing, new weak coupling or analysis admission.

## Development checks

```sh
cargo test --profile iter --offline --locked --test transverse_contours --test layered_columns --test concave_boundary --test partial_removals
cargo build --profile iter --offline --locked --example layered_section
python3 scripts/check_transverse_contours.py target/iter/examples/layered_section /tmp/sct-crossing-check
```

Use Python with FreeCAD, SolidCraft CLI on PATH and an unused directory.
The script reads only names and dimensions from the 22 review examples.
It emits the same three commands as the two histories at
`6342d2359:scripts/experiments/strong_fem/crossing.json`. Both specify
H = 8 mm and K = 16 mm. Apply those heights to the 20 planar variants.
The test adapter translates the unsplit profiles and intervals. Only
the oracle reads STEP. Production code has no box or cylinder template.

SolidCraft checks every feature and exports a closed solid. Check extents
and the cylindrical face. FreeCAD independently fuses two boxes and subtracts
a cylinder. Against each reference STEP require a single valid native solid,
zero measured differences in both directions, and agreement of STEP and
direct quadrature volumes (relative error below 1e-6). Also compare the
host measurement with the analytic circular segment (below 1e-6), and
quadrature with that formula (below 1e-8). Audit the exact source intervals
on the surviving edges and every tool span. Repeat after rotating, translating
and doubling the native input, then applying the inverse transform.

The Rust tests exercise 50 seeded cuts with varying heights, signed offsets,
orientations and scales. Include a cut through two different edges, one
closed polynomial quadratic spline with nonuniform knot spacing, and refusals
for contacts, irrational events, incorrect order, invalid heights and
unsupported intersections. The overlay suite also admits four crossings. These are development tests, with
no held-out claim.
