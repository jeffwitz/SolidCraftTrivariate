# Alternative topology around an extruded spline tip

Offline construction in a local window. No substitution into the native
history. The input is an audited clamped native tensor atlas with cubic
first axis, wall on the second axis and thickness on the third. Try cyclic
world frames. Look for two distinct parent sides with common axial limits,
positive weights constant along each cubic, stationary planar controls
through the thickness and monotone heights. Require matching start
abscissas, a shared tip and strictly increasing abscissas with opposite
strictly monotone ordinates. These predicates find candidates. They do
not determine which side is material or exclude a nearby third feature.

Use half the opening as margin above, below and beyond the tip. Split
each cubic at its parameter midpoint. Rule each half to a straight side
of the outer window, reverse orientation where necessary and extrude
through the original height. Each output is a polynomial (3,1,1) volume
with unit weights. Coordinates in the control dump use the reported
frame. Internal lines are shared exactly. A simple outer loop with a
monotone notch bounds the four charts. Positive determinant and
cancellation of internal oriented sides give winding number one inside
and zero outside. Independently compare the integral of the four
determinants to the area between each original curve and its horizontal
edge plus the rectangular extension, times height.

Use the existing compact pocket Bernstein certificate. Divide the lower
planar determinant bound by upper bounds on the two derivative norms
from their control hulls. The straight axial factor cancels. An incomplete
positive proof refuses this candidate. No geometric approximation.

```sh
export PYTHONPATH=scripts/experiments:scripts/experiments/compact_pocket
python3 scripts/experiments/tip_section.py build/jet/feature.json "$HOME/solidcraft-artifacts/tip-partition"
python3 -m unittest discover -s tests -p test_tip_partition.py
```

The left panel sketches the sweep split at the tip for this study.
The right panel uses the constructed chart boundaries.

![Local sweep and replacement](local-tip-partition.png)

The crossed study yields one candidate on sweep parents 42 and 41
over heights 46 to 50 mm. The ideal window contains 17.097382918683
cubic millimetres of material. Each normalized determinant lower bound
exceeds 0.056. This checks only the local construction. The host atlas
still needs clearance and material-side checks, an exact complementary
partition including the existing fillet, matched incidences and a new
mechanical solve. A straight side in physical space need not be an
isoparametric restriction of a neighbouring chart. Preserve design
identity and refuse a splice if the surrounding traces cannot be matched.

Tests cover 50 seeded translated and scaled trapezoid pairs with
independent area and shared-edge checks, cyclic sweep frames, malformed
walls and nonpositive thickness. The real cubic study is a diagnostic.
