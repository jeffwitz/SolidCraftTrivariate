# Curvature-first THB on mixed sections

Experimental option of [mixed physical mechanics](mixed-physical.md).
Start from a certified partial or strip stream with the existing homogeneous
job, a positive box and an exposed concave graph of height over the common
sweep axis. Keep the sections immutable. Both the straight extrusion and
the rounded end are integrated. The refinement targets the lateral cavity
walls swept in the depth direction. A through wall parallel to the clamp
normal or a convex collar alone gives no such marker.

Group coincident graph traces on each slab by their exact Bernstein rows.
Cancel opposing depth intervals, including partial overlaps. Require
consistent order of their endpoint graphs and simple incidence. Different
traces do not cancel by proximity. Sample the signed curvature from the
first two derivatives, relative to the outward normal. Ignore straight
pieces and convex bending for marking. Keep the physical frame of the
constructor. Split the two transverse directions, close clamp pairs and
use the existing truncated Q2 extraction, 0.001 support extension, load
and solve. An optional single coarse solve reweights the geometric marks
by the sampled traction defect on these same free walls. This localized
quantity is a placement heuristic, not a global error bound.

Use the mixed section primitive rule on active rows, with no dense
five-dimensional power table. Keep the original sweep clipping, angular
integration, volume and fill checks. The budget limits the hierarchy before
assembly. Refuse missing bends, inconsistent sections, bad dimensions,
excessive workspace, insufficient budget, failed support extension, load
or equilibrium checks. Do not select a different solver or atlas.
The previous uniform and central-band modes remain available.

Exercise at least 50 seeded curved sweeps, including translations,
axis permutations and scale changes. Check analytic curvatures, unchanged
inputs, partition invariance across partial joins, volume, area, clamp,
reaction, scale and independent field evaluation. Include near misses and
a separate pointwise comparison on the known cut. Sharp edges, arbitrary
three-dimensional surfaces, complete equilibrium estimation on the mixed
boundary, global U-spline fields and automatic desktop selection stay
outside this option.

## Use and interpretation

Build the examples with `cargo build --locked --release --example mixed_moments --example physical-grid-cells`.
Use the history and job described in [the mixed driver](mixed-physical.md).

```bash
B="${CARGO_TARGET_DIR:-target}/release/examples"
SCT_THB_STENCIL=rust PYTHONPATH=scripts:scripts/experiments \
  python3 scripts/experiments/mixed_physical.py "$HISTORY" "$JOB" \
  --kernel "$B/mixed_moments" --grid-kernel "$B/physical-grid-cells" \
  --route strips --cancel-dividers --auto-thb curvature --output "$OUT"
```

Replace `curvature` by `pilot` to do one preliminary solve. With either
option the defaults are 21 intervals along the longest side, at most
five transverse halvings and 65,000 free components. Override these
with `--count`, `--depth` (1–6, at least 3 for the pilot) and `--max-dofs`.
The original uniform default stays at 9. Use a fresh output path.
The grid helper is optional with NumPy assembly. No external reference
or saved displacement is an input.

For an exposed lateral graph (x(t), z(t)) use the signed curvature
(x′z″ − z′x″) divided by speed cubed, with sign reversed for a lower
face. The first two bands extend 2.4 parent cells around concave bends.
Thereafter use a three-cell halo where the smaller transverse parent
pitch times curvature exceeds 0.12. Increase that threshold by factors
of 2 to the quarter power to meet the budget. The optional pilot
multiplies curvature by sqrt(1 + min(3, r)). Here r is the RMS magnitude
of the computed free traction along the exposed depth, from five Gauss
points, divided by the applied traction magnitude. The load direction
enters through the pilot solve. Keep the two geometric levels even where
traction is small.

Count uncut scalar sites after clamp pairing, times three, before
the small-support extension. This conservative test can leave unused
DOFs. Refuse more than 80,000 leaves or 24 million lookup entries.
On this path store moments only for leaf rows. Integrate volume and
load by the existing mixed primitive rule at order 23. Column markings
are constant along depth. The Cartesian lattice can still couple
disconnected material through a void. Graph derivatives, sampling,
placement and stress are numerical. No new geometric tolerance or
certificate is introduced.

```bash
PYTHONPATH=scripts:scripts/experiments SCT_MIXED_T3=1 \
  python3 -m unittest discover -s tests -p test_mixed_curvature.py
```

A third choice, `--auto-thb graded`, keeps the 2.4-cell halo and
uses the dimensionless angular test **on every level**. It starts at
0.12 and lowers the threshold in eighth-octaves down to 0.06 as long
as the hierarchy fits. If the first proposal exceeds budget, it raises
the threshold instead. This mode avoids spending two whole levels on
nearly straight walls. It needs no pilot. It can refuse a very gentle
wall when no marker meets the scale criterion. The 65,000 limit counts
components before removal of weak and void sites.
