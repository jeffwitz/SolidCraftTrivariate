# Native lip of a smooth through-cut in rounded stock

A 0.25 mm treatment of the cubic through-cut needs two constructions:
a contact curve in the cap and a volume connecting it to the extrusion
wall. The public user selection denotes the complete lip. The results below
exercise the kernel assembly with its six incident sector spans.

## Contact geometry

Reproduce the first obligation with Rust and Python 3 with NumPy:

```sh
cargo run --quiet --bin solidcraft-trivariate -- build tests/regressions/rounded_stock_cut_lip/through-cut.recipe.json /tmp/through-cut.json
python3 tests/regressions/rounded_stock_cut_lip/check_contacts.py /tmp/through-cut.json
```

The six half-spans of the three source cubics have constant positive weights.
Collocation proposes one polynomial Bézier per half-span. The verifier rounds
each control to 1 nm and computes five polynomial inequalities in exact
rational Bernstein arithmetic on the closed interval. With tangent H, error
vector E from source to candidate, and S = H·H, it proves S > 0, the
material-side sign, signed normal displacement within 0.0005 mm of the
request, and tangential displacement smaller than 0.0005 mm. Together they
give Euclidean deviation below 0.001 mm. The six successful degrees are
5, 4, 4, 5, 6, 6. This is a per-span diagnostic. It does not certify joins,
the swept volume, or stock clearance.

## Volume and interface obstruction

The existing certified piecewise-linear offset needed 64 spans for the
first sector of the sharp plate. On both caps the resulting closure
of isoparametric cuts failed with `mapped_cut_child_control_exceeds_i64`.
The alternative above avoids those particular splits at the contact stage.

On the plate with a preceding 2 mm top round, the lower layer is affine
in height and the upper layer is quadratic rational. The latter fails
`curved_collar::layer` with `UnsupportedPrism`. From the bottom the same
refusal occurs when the column reaches the upper layer. Both checks precede
construction of the chamfer or fillet section.

In the rounded layer the axial homogeneous controls are proportional to
(10,1), (12,1), (24,2), giving z(t) = 10 + 4t/(1+t²). Replacing its height
law by an affine extrusion changes the protected shared map by exactly
3/5 mm at t = 1/2. For the upper lip, the requested wall contact at
z = 12 − 1/4 needs t = (8 − √15)/7. Exact rational knot insertion at that
height is impossible in this chart.

A remaining candidate would keep the exterior chart and use a separate
interior axial law with one shared transition surface. Its volume proof
must cover injectivity and occupancy of that transition over the full
parameter domain, exact interfaces at the rounded outer boundary, and any
contact displacement introduced by approximation. The current prism proof
does not apply. Both the straight-section chamfer and the circular-section
fillet on this cubic cut remain unqualified in the native kernel.
