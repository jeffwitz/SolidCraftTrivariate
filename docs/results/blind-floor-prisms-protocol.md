# Claim freeze: triangles in the C5 blind-floor plug, before refinement

Base `45ac634b`. All C5 parts are exposed. This is a new bounded geometry
and conditioning diagnostic, not a second rim study or an article change.
Freeze before evaluating any new partition or measuring the local baseline.

Use J3-R after (SHA in `recipe-cross-web/report.json`), built from the
original inputs. Follow the lateral floor tag, not the standalone pocket.
Keep all operations, wall strips, floor and back planes, footprint arcs,
Y stations, the web and the entire remaining solid fixed. Replace only
the material closing the blind hole *behind* the floor, up to the back.
Original H: four lanes, three-quad pairs at the two turns. Compare:

* A: keep the original lanes, bridge each of the four turn arcs to the
  straight station chain: a triangular end panel at each extremity, two
  quadrilateral panels between them. Also report four equal lanes (E).
* B: two equal lanes. Connect all turn arcs to the chord midpoint.
* C: three equal lanes. Two alternatives per turn: advance from the first
  to second interior chord node on either interior arc. Report both, select
  smaller maximum sampled 3D condition per end, first on ties. Use no
  interior pole, no new cut on the footprint. Invalid candidates stay out.

Require straight-sweep hypothesis, exact polynomial restriction of the
same footprint, exact matching side incidences with no hanging nodes,
strict Jacobian and κ₂ ≤ 50 on the closed new cells. Use unit square and
unit **equilateral** triangle cross sections and unit axial length in the
reference. Also report raw right-simplex κ and each layer separately.
Measure max SVD κ over 33×33 including edges (collapsed sampling only,
uncollapsed derivatives), prove a conservative bound from rational
Bernstein derivative envelopes by subdivision (depth ≤ 16). Target next
integer above sampled max, fall back to 50. Report failure if no proof.
Independent signed area and volume via boundary Green integral versus
positive Jacobian quadrature and original. Report all candidates, counts,
including extra partition savings outside the plug (must be zero). A
local simultaneous improvement requires fewer cells, strict validity and
an upper bound below a witnessed H condition. Report cap-only separately;
no whole-solid improvement inferred. Hold out a rescaled cyclic frame and
one extra stock-depth replay (39 mm) until executable committed. Include
50 seeded transformed triangles with exact analytic straight controls and
refusals. No recomputation of the prior displacement and stress claims.

Secondary: assemble an isolated **matrix diagnostic**, no load, on the
same straight plug using unlifted conforming quadratic Bernstein (triangle
P2 or quadrilateral Q2, times axial P2), material as C5. Eliminate all
coefficients on the mantle shared with the retained hexes, both ends free.
Report size, SPD and extreme-eigenvalue ratio before/after diagonal scaling,
q6 vs q9 (flag >1% variation), not a whole-body solve or a proxy for
stress accuracy. Local stiffness improvement requires both ratios lower
at both orders. Do not select any design by a stress or eigenvalue result.
