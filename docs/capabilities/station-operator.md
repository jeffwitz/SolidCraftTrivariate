# Capability: one parent per chart for rigid station laws

`stations::build` takes an immutable `RegularSection`, an orthonormal right-handed
rational frame and a `Law`. Positive straight lengths and one to four exact
quarter turns around either section axis (offset with strict control hull
clearance) are admitted. The first tangent is the frame normal. An axis
crossing the section is outside this constructor, not an instruction to
switch to the existing axis-core builder. No change to its results. No
approximation: all distances in mm on the quantized input.

## Stored map

The three homogeneous columns of each station act on `(X,Y,W)` of the
section. Restrict exact linear or quadratic station controls, elevate straight
legs if needed, join consecutive segments at C0, and clear one gauge for the
whole parent. The rational quarter has angular law `2 atan(t)` on `[0,1]`;
its end weight is twice its start weight, not a rounded square root. At least
three uniform restrictions put each arc under 45 degrees (derivative <= 2).
Geometry proposes extra spans from radius, length and chart size. Exact
interface and orientation checks apply to the emitted parents. A full turn
identifies the end traces explicitly, never two coincident cap walls.

## Proof and refusals

The certified simple section is transported isometrically. In one turn the
positive polar radius and the strictly increasing unwrapped polar angle give
an inverse up to the identified seam; along a line use signed plane distance.
The two section columns are orthogonal to the path derivative, whose length
is constant on a line and `radius * 2 Δt / (1+t²)` on a restricted quadrant.
This proves strictly positive Jacobian on closed spans independently of the
quality cap. Compare each planar singular value and the axial speed via
exact Bernstein bounds. A missing condition proof is reported, not a false
intersection. Analysis deferred. Refuse nonpositive length, unsupported arc,
frame error, unproved clearance, storage overflow or failed incidence.

Use `cargo test --profile iter --locked --offline --test station_operator`
for seeded identical-solid controls (50 pairs), transformation tests and
near misses. The separate campaign compares moments, inverse material and
analytic volumes to the legacy prism and turn, not layouts.
