# Separating curved rims from holes in column sections

Only the optional column planner proposes these extra cuts. An extension
from a concave arc can run along the rim or duplicate another extension,
leaving an incomplete oriented boundary. A hole prevents using the intact
outer disk alone.

Project every curved outer control hull and every whole hole onto the
directions of affine rim edges. In each open gap consider the midpoint
and the two trisection points. A separator must cross exactly two affine
outer edges strictly inside their parameter domains, with no other
contact. Split those edges exactly. Preserve the concave chains and use
the existing ring planner for the holes. Screen the proposed separators
for planar skew before choosing a chart. Keep a single height-dependent
refinement and all original limits.

No tolerance on the quantized input. The projection bounds use positive
rational weights. A candidate still requires oriented material coverage,
positive certified charts and the complete native audit. Tangencies,
unresolved intersections, failed orientation, distortion and cost checks
remain grounds for refusal. No change to solver admission.

Run `cargo test --test column_separators` for the public step pair,
50 generated histories with changes of frame, scale, tool radii, position
and heights, plus touching tools. Check material membership and volume
against the two half-cylinder cuts and the independent bore.
