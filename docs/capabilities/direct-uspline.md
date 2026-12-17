# Sketch-driven U-splines for two orthogonal removals

**Capability · experimental.** Start with a stock section, a through sketch
and extrusion, a side sketch in its attachment frame, a blind depth and
an optional upper perimeter radius. The admissible projections, units,
positive-speed and ordered-band tests, clearance, contact degeneracies and
refusals are those of the [mixed sweep](mixed-sweep.md). The optional
radius must be positive. The original physical spline space and completed
CAD volumes are never built for the cuts. Only the empty stock is audited.
No host Boolean, external solver or document change.

## Build the smoother profile before the solid

Start a separate run at every authored or projected arc event. Inside a
run, the common projection x is one cubic subdivided by the profile
enclosure. The ratio of the right and left handles at a subdivision is
the ratio of their parameter lengths because the original derivative is
strictly positive. Recover lengths h up to one common scale. Preserve
each ordinate at the existing knots and the two outside handles.

For left and right lengths a,b and consecutive values L,F,R solve for
one third of each knot derivative d by imposing equal second derivatives.

    b d[i-1] + 2(a+b) d[i] + a d[i+1] = b(F-L)/a + a(R-F)/b

Positive lengths give strict diagonal dominance. Use rational elimination.
On each interval the two interior controls are F + h d[i] and
R − h d[i+1]. The reconstructed profile may differ from the earlier
independent cubic fits. It must pass the **original** homogeneous Bernstein
enclosure against the source NURBS over every interval, with APPROX/2 per
coordinate. If it does not, bisect the *run of intervals* and retry. Never
insert a new geometric station. At a singleton retain the already
certified fit. This makes no claim of optimal segmentation. Recheck
ordering, wall contacts and clearance with the new coefficients.

Build material directly between the resulting graphs. A triangular
Bernstein section times a depth interval closes the taper behind the
pocket floor. Its apex has a single control per depth layer. Keep C⁰
on incident faces. The perimeter round uses the existing rational ramps
and miter, including their declared boundary singularities. Order the
remaining faces and extract [standalone U-splines](post-uspline.md).
The working mesh still needs rectangular closure and gauge matching.
Smooth profile curves are necessary on the affected joins but do not
override the admissibility rules at extraordinary edges.

## Use and coverage

Rust entry points are mixed_sweep::direct::plan for sketch inputs and
direct::from_operations for existing histories. Call prepare with the
working cell budget, then extract. Standalone Bernstein nets require
only the resulting spline. Keep the plan for parent provenance if needed.

```sh
out="$HOME/solidcraft-artifacts/mixed-sweep/usplines"
mkdir -p "$out"
unzip -p docs/results/crossed-localization/inputs.zip feature.json > "$out/feature.json"
cargo run --locked --release --example post_uspline -- "$out/feature.json" --direct --time
cargo test --locked --release --test mixed_sweep direct_ -- --include-ignored --nocapture
```

[Protocol](../results/direct-uspline-protocol.md) and [observations](../results/direct-uspline.md). Test 50 generated
diamond pairs and 10 reserved pairs, with and without a round, including
scale, translation and quarter turns. Also check the original spline pair,
rotated circular cuts, excessive radius and zero radius. The analytical
volume, exact interior-point and sparse column tests are independent
of the clamped solve. No mechanical or universal smoothness qualification.
