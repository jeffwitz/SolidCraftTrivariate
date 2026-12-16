# Mixed spline construction from orthogonal cuts

**Capability · experimental modeler (Rust).** The input is a rectangular
stock sketch with one through removal and one blind transverse profile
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

The lateral floor must lie beyond the entire bore, strictly inside the
stock. Refuse flat end walls, unproved graph order or speed, bad attachments,
missing overlap, unresolved turns, unmatched station coverage, unsupported
edits, a failed exact lift, and insufficient clearance. A round requires the
local height to point up. Do not ignore a later operation. No B-rep fallback.

## How material is constructed

Work in the right-handed cutting frame (projection, height, normal depth).
At fixed projection, keep the full height behind the floor. In front, take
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

## Shared basis and limits

The scalar space is cubic in the sweep coordinate and affine in each
transverse interval, restricted to affine rows on the triangular lattice.
At the apex the two rail values coincide. On a station the value and the
physical projection derivative at fixed height and depth are bilinear.
Equate their four coefficients via corner values on each overlap. Subtract
the motion of both transverse intervals before dividing by sweep speed.
On a rail match cubic traces, then cross-multiply the two width-scaled
derivatives and equate every degree-six coefficient at both ends of the
other transverse direction. This enforces C¹ in the physical reference
volume, including the prism joins, wherever these charts are regular.
Sharp exterior edges remain sharp.

Exact sparse elimination gives the extraction from independent controls.
Check the complete residual, partition of unity and coordinate reproduction.
The lift can be signed and have long supports. This is a constrained mixed
spline construction inspired by [Thomas et al.](https://doi.org/10.1016/j.cma.2022.115515).
Nonnegative local U-spline bases and arbitrary topology remain open.
Do not infer design freedom or mechanical accuracy from the rank.

## Optional circular perimeter

Plan the clear top layer of thickness R and the four edge strips before
solving for the basis. Each strip has width greater than 2R. The back
strip ends at the floor. The front strip stops short of the through bore.
For each horizontal coordinate let l or m be the square of the remaining
fraction of its edge strip, one on the exterior and zero beyond the strip.
For normalized top height t set

    w = 1 - t + t²/2
    D = R t²/(2w)
    inward offsets = (l D, m D)
    height above layer base = R t + (l + m - l m) (1-t) D.

This gives a quarter circle on each wall and the same radial inset at a
miter. Add three scalar functions for these displacements to the extraction
and store their linked radius vectors. The active nets have degree (3,3,2)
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
The viewer receives independent nets. The optional diagnostic stream exports the sparse
extraction and incidence windows for a second implementation. It evaluates
the final weighted basis, differentiates by complex step, and inverts the
two physical Jacobians at four interior points per join. It reports maximum
position differences relative to the bounding box length, absolute basis
value differences, and gradient differences divided by the greater of the
largest gradient component on either side and the inverse box length.
A binary64 discrepancy of 1e-8 or greater fails this diagnostic. The
symbolic identities provide the proof over the regular open interfaces.

The tests cover the original pair of splines, changed depth, oversized
round, invalid frame, mismatched entry, equal-radius cylinders with an
analytic overlap, and 50 seeded diamond pairs with varying sizes, placement,
rotation and scale, each with and without a round. Independent cubature
of the exported nets is diagnostic. No stress or efficiency claim.
