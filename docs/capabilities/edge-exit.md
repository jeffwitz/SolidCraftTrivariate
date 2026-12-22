# First boundary of an oblique through cut

**Capability · Rust geometry.** Call
`section_patches::side_exit::compile_oblique(&Request)` with the box,
one ordered closed NURBS sketch and the direction. The result is the
**remaining material**, not the tool. There is no input for an exit face,
a seam, a chart count or a correspondence. `exit()` reports `Side`,
`AcrossEdge` or `Opposite` only after certification. The narrower
[`compile`](side-exit.md) still requires a side-only exit. No route change,
host Boolean or fallback on refusal. These are fresh constructions, not
in-place edits or authority to discard a previous layout under U0-E.

For a vector with both lateral components nonzero, see the
[spatial first-hit diagram](vertex-exit.md). It admits one, two or three
first faces, including a chord between two sides with no bottom exit.

## Replay: change only the slope

```sh
cargo build --release --locked --offline --example side_exit
bin=target/release/examples/side_exit
"$bin" run-a 3/4
"$bin" run-b 2
"$bin" run-c 6
```

Use new output directories. Each contains `passage.json` and `passage.step`,
the latter exported from the reopened native body. The [example](../../examples/side_exit.rs)
submits the **same single closed spline** each time. The three results
are side only, across the edge, and opposite only. There is no promise
that all intermediate slopes will pass the certificates.

## Geometry and admissible inputs

Use the [side-exit frame, input checks and rail clocks](side-exit.md#inputs-and-limits)
but require the sketch control hull strictly inside the **entry rectangle**
`(0,W) × (0,L)`. In local coordinates `x` is distance from the side,
`y` is parallel to the edge, and depth `Z` is positive into the stock.
The parallel direction is `(-1,0,s)` with `s > 0` rational. The box height
is `H`. The first hit of a generator from `(x,y)` is given by

```text
e = H/s,   d(x) = min(x,e)
(X,Y,Z) = (x - t d(x), y, s t d(x)),  0 ≤ t ≤ 1.
```

For `x < e` the ray hits the side `X=0`; for `x > e` it reaches `Z=H`.
The line `x=e` maps to the box edge. It is **not** a new design curve.
If the hull straddles the line, require exactly two transverse intersections
and one chord. Zero or one Bernstein sign variation per clocked chart
(excluding zero coefficients) excludes additional interior crossings.
At a chart endpoint check the two one-sided derivatives; no tangency,
overlap, unresolved root or multiple chords. The chord midpoint
must give a certified one-turn polar fan on both the input and
the constructed contour. This can admit nonconvex contours, but not every
simple loop. A hull that overestimates the actual crossing can be refused.

### Exact or bounded on quantized input

At an interior crossing, isolate the zero of `Xh - e Wh` in the homogeneous
Bernstein net. A Farey bracket excludes rational roots only once its next
denominator exceeds the absolute primitive leading power coefficient.
Use an exact split for a rational root, **even above** the proxy denominator
budget. An exhausted isolation budget is a refusal, not an approximation.

For an irrational root, select a rational parameter `u` (denominator at
most 8192) with proved parameter error `du`. Split there and elevate to at
least cubic if necessary. Add `delta = e Wh(u) - Xh(u)` to the homogeneous
x-coordinate at both copies of the junction and their first neighbours.
This preserves the old end jets, a common tangent at the join and positive
weights. Recheck the fan, enclosure on each side and all volume proofs.
`y` is unchanged at equal parameters. Matching each half-chart linearly
to the ideal half moves its parameter by at most `du`. Thus the distance
between matched wall points, including the entry, both exits and their
edge endpoints, is bounded by

```text
max(1,s) ( |delta| / min(Wh_i) + max_chart_speed du ).
```

The first term follows by positivity and partition of unity. The lift at
fixed `t` is continuous, piecewise affine and `max(1,s)`-Lipschitz. Take
the maximum over all cuts; require `deviation() ≤ APPROX` (default 1 µm).
A zero result means exact. Otherwise every wall region records method,
domain and rational `bound_mm` under `wall_approximation` in its existing
metadata. `sketch_clock` records the source clock at the rational split,
not an assertion that the corrected control points equal the sketch.

## Material and regularity

Reserve a strip `[a,b] × [0,L]` halfway into each clear margin. For a
single exit, limit these margins to the active side of `e`; for mixed
exits use the full entry width. Pair the two chord endpoints with the
outer stations at `x=e`. The polar correspondence and positive Jacobians
cover the planar annulus once. Require every sector to lie on one side of
`e` by its two boundary nets. Thus the piecewise lift is rational on every
sector, with identical traces on the two transition seams. Its inverse is
`x = X + Z/s`, `y = Y`, `t = Z/(s d(x))`; `d(x) > 0` throughout the strip.

Clip the rectangular `(X,Z)` section by the two exterior rulings of the
strip using the same invariant `X + Z/s`. Walk the remaining box corners
in boundary order, connect each polygon's vertex mean to the midpoints,
and sweep its convex quads along `Y`. Only the two complementary regions
are filled. The shared half-stations and `Y` knots identify the interfaces;
verify the exact traces, orientation and complete face accounting in the
native body. For mixed exits the fills are a triangle and a quadrilateral
before subdivision. No generator is squeezed to zero length.

**Map regularity.** With `n` uniform axial layers, the [side proof](side-exit.md#regularity-and-checks)
uses `x/n` in place of `x/2`. For opposite-face sectors let `l=e/n`.
With `det M ≥ d₀ > 0` and `||M||²_F ≤ f` on a planar span:

```text
det J ≥ d₀ s l
||J||²_F    ≤ f + (1+s²) l²
||J⁻¹||²_F  ≤ (1+s⁻²) f/d₀² + 1/(s l)².
```

Here the last inverse coordinate has derivative `1/(s l)` in depth.
Require positive determinant and `κ₂ ≤ 50` on **each closed unit span**,
including both one-sided maps at the exit change. Use the existing straight
sweep bounds for the fills. Search 2–8 subdivisions per full chart, scaled
to the retained interval; mixed and opposite exits may use 2, 4, 8 or 16
axial layers. Refuse missing proofs, incompatible or unrepresentable traces,
failed native encoding, or exhausted budgets without modifying prior data.
**Analysis:** no basis, quadrature or mechanical qualification. No component
along the shared edge, arbitrary B-rep clipping, host feature or edit replay.

## Independent checks

`tests/edge_exit.rs` checks the single spline and separate entities, all
three exit sets, off-centre rational and irrational conic hits, refusals,
three named designs and 50 seeded designs in five placements each. Vary
only the height of a non-cubic box as a second independent switch: the
volume removed at a central hit follows from the first moment of a
semidisk, not the generated partition. Check
plane membership and both coincident edge joins on saved coefficients.
Compare the stored volume and centroid to integration around the original
sketch using Green's theorem with column depth `min(s x,H)`, independently
of the chosen seams. Numerical comparisons are diagnostics. The independent
exact tensor oracle reads the JSON alone. Build `build/sweep-occt` as in
[side exit](side-exit.md#regularity-and-checks) before the STEP check.

```sh
cargo test --release --locked --offline --test edge_exit
cargo test --release --locked --offline --test edge_exit generated_invariance -- --ignored
SCT_SWEEP_OCCT="$PWD/build/sweep-occt" cargo test --release --locked --offline \
  --test edge_exit occt_step -- --ignored --nocapture
python3 tests/references/side_exit_bounds.py build/edge-exit-cases/*.json
```
