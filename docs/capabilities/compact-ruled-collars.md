# Capability: exact ruled collar storage

For a closed cap treatment, keep the original equal-weight ruled residuals
when they fit. Only on arithmetic overflow, try the **entire** set of
strips and layers using the same positive radial gauge. No change of
curve parameter, part size, normal template, topology, file format or
tolerance. Arithmetic is exact on quantized inputs. This is not a new
admission of offsets or of singular maps for analysis.

Remove univariate homogeneous factors using the shared primitive tensor
operation. Multiply the back curve by a positive affine factor matching
both endpoint weights to the front, then elevate both to the same degree.
Try a common back multiplier λ = 1, then consecutive positive integer
ratios and reciprocals up to the storage bit width. Require positive
weights, original degree budget and whole-family encodability; never
round, accept a partial result or switch engines.

For front/back weights A(s), B(s) (including λ), the new map traverses
the old straight spoke at `u = v B / ((1-v) A + v B)`. Its derivative
`A B / ((1-v) A + v B)^2` is strictly positive on the closed interval;
its longitudinal correction is parallel to the spoke. Both ends are
fixed. At either longitudinal end every strip induces the same radial
map, even on reversed neighbours. Equal axial weights and exact common
translation of both rails prove extrusion. Recompute the original
endpoint determinant polynomials on the stored rails, preserving any
explicit constant-back collapse. Still require the complete incidence,
map, provenance and material audit on the assembled result. No new κ
bound, mechanical qualification or treatment of general spline normals.

Regression: `cargo test --profile iter --locked --offline --test
edge_treatment_curved noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature
-- --exact` (unchanged 1/8 mm chamfer and fillet, analytic volume, replay,
STEP); `cargo test --profile iter --locked --offline --lib curved_band::`
includes 50 generated pairs with independent rational clocks and translated,
permuted, scaled copies, shared spokes, damaged weights, unrepresentable
endpoints and immutable refusal.
