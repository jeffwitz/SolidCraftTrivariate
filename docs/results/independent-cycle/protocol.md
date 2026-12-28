# Independent layouts · protocol before mechanics

Use the [frozen recipes](../../../scripts/experiments/strong_fem/independent.json)
chosen by geometric obstruction alone. In a geometry search on 116 mm
wide stock with a U hole and one or two separated neighbours, the early
overflow candidates at trial 10 and 5 give M4 (two openings, development)
and M5 (three, internal repeat). Both layouts differ from M in boundary
topology. All share a four-interface contraction mechanism. No coverage
claim. Freeze the pipeline before the M5 solve. Reserve both the repeat
and the opening probes as separate checks.

Recreate in SolidCraft CLI and use that STEP only for verification and
independent FEM. Build from the same dimensions through the existing
bridge planner. Require one valid solid per side, zero measured material
differences, matching boxes, relative volume within 1e-6 and regular
spans. Verify the four oriented maps on the native graph exactly.
No fallback or edits to the saved shape.

Use the [M load and field definitions](../contracting-fields-protocol.md)
with the actual length, width, thickness and physical interface segments.
Clamp x=0, apply -Z 1 MPa on x=L. Use 1.13 mm offsets on both sides
of each cycle segment and 2.13 mm material-side offsets on every opening
edge. Two depths, three fractions as before. No sampling at sharp edges.
Use the same relative screens, normalized by actual force and length.

- Reference is cubic STEP FEM with 10 mm bulk, 4.5 mm wall and 1.5 mm
  probe targets. Independently mesh at 2.0 mm probe size as stability
  check. Require 1% work and displacement and 5% tensor and von Mises
  differences on each group. Unstable references remain inconclusive.
- Use the unchanged one-pass transfer on (4,3) and (6,3) planar and
  thickness counts. Repeat (4,3) at 12 vs 8 planar Gauss points.
  Compare a uniform (8,3) control. Report free counts. Require final
  transfer work gap <=2%, work change <=1%, quadrature change <=0.1%,
  equilibrium residuals <=1e-6 and each region <=2% displacement and
  <=10% tensor and von Mises error on each part.
- Proceed to a separate experimental Rust port only if the two
  transfer cases and both reference checks pass. No change of default.
  Record all misses. A control is diagnostic.
