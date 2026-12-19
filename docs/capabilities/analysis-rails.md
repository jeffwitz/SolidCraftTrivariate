# Sketch analysis rails (S0, offline capability)

`analysis_rails::plan` takes one operation identity, an ordered cycle of
identified clamped planar `NurbsCurve2` entities (quantized integer XYW,
positive weights, limits of `exact::nurbs::extract_clamped_bezier`), optional
strictly ordered rational protected events inside each knot domain, a
requested speed ratio ≥1 and a finite chart cap per entity. The calling
operation owns the sketch frame and resolves intersections, projection
extrema and other constraints **before** passing their parameters. No search
for those events, self-intersection proof, CAD edit or material assertion.
Entity endpoints are always retained. Output is a cyclic adjacency in
input order, with operation, entity, source interval, positive fractional
linear map, new time interval, homogeneous controls and speed² bounds.
A corner records failure of positive collinearity of exact endpoint tangents,
not tolerance-based semantic intent. Reported removed knots are not CAD edits.

## Exactness and regularity

1. Extract spans in one homogeneous gauge. Greedily combine unprotected
   consecutive spans of the **same** entity only after removing all copies
   of the knot with exact reinsertion and checking positive weights. Use the
   source knot coordinates, not equal durations. Keep unproved joins as
   `RetainedKnot`; a protected station can also cut a span exactly. This is
   not maximal rational simplification. `ClockSplit` is a chart break only.
2. For homogeneous controls Hᵢ of degree p, the change
   `t = λs / (1-s + λs)`, λ>0, gives Hᵢ' = λⁱ Hᵢ after multiplying through
   by the positive denominator to power p. Endpoints and locus are unchanged.
   Try identity, then a rational proposal balancing endpoint speeds, then
   bisect the parameter domain. No approximation allowance is consumed.
3. For H=(X,W), expand `N = |X'W-XW'|²`, `D = W⁴` as degree 4p Bernstein
   polynomials. D has positive coefficients; N/D is a convex combination
   of coefficient ratios. Hulls (up to three proof splits deep) give exact
   speed² bounds on each closed unit chart. Positive lower bounds, ratio cap
   and strictly positive weights are required; a stationary endpoint refuses.
   Assign chart durations proportional to rational upper estimates of the
   upper speed relative to the smallest upper speed. Recheck all combined
   one-sided bounds exactly after dividing by duration². No parametric C¹
   promise at a chart seam. A source run length is at least the square root
   of its lower squared speed on a unit interval, and at most that of its
   upper bound: size short rails against the requested metric, never delete.
4. Check oriented projective closure. Distinct homogeneous end scales may
   remain; equalize gauges **before** any shared face proof. Atomic refusal
   on malformed identity, event, unsupported NURBS, open cycle, nonpositive
   or unproved speed, excess charts or bisection depth (16). Exhaustion is
   not proof of geometric impossibility. No analysis field or solve here.

`cargo test --locked --offline --release --test analysis_rails` includes
50 seeded parabolas with a known polynomial oracle, the same curves moved,
rotated and scaled, protected cuts, changed curvature and invalid inputs.
`examples/recipe_rails.rs` is a nonpersistent diagnostic for existing
untreated contour records; it takes no operand or fitted boundary.
See [ordered work](recipe-hex.md) and [J0 protocol](../results/recipe-rails-protocol.md).
