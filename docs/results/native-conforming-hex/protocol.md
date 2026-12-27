# Claim · diagnostic of conforming finite elements from trivariate volumes

Freeze before measurement. No production change or H0 admission. Use only
the native bodies listed in SHA256SUMS, without STEP, geometric recognition,
new geometry, node snapping or a host mesher. Develop on rect_sketch_plate,
counterbored_plate and flange_6_holes. Reserve the other 16 bodies for
one replay after freezing the algorithm. These public inputs are neither
blind nor independent designs. Include all failures.

Question: can an analysis-only tensor subdivision give standard, fully
face-conforming Hex8 and curved Hex20 elements on these regular columns?
Propagate knot breaks and declared window endpoints in both directions
through oriented interface maps until stable. Budget per input: 512 marks
per parent axis, 1,000,000 cells per mesh. Report the native span count,
the minimum with these imposed marks and the final counts. Use an estimated
6 mm target (edge length heuristic, choose the largest count on each
shared interval class). Also inspect the counterbored plate at 3 mm.
Generate both orders from the same grid with shared indices. Do not tune
the size after looking at quality. Evaluate midside nodes on the trivariate.

Require matching mapped nodes (relative discrepancy at most 1e-10 of
the model diagonal, diagnostic only), reverse local face cycles including
edge midpoint identity, one owner on the declared exterior and two
everywhere else, connected element graph, and closed oriented external
edge pairs. Check exported connectivity independently using FieldCraft
deck.read and mesh.quality. Record nonpositive and undecided Jacobians
as failures. Report distortion separately using the host defaults when
available. No inference of global injectivity, boundary tolerance,
mechanical accuracy, stress continuity or applicability to singular fillets.
A standard polynomial finite element approximates a rational boundary.
Keep that error distinct from interface matching. A finite counterexample
does not rule out a different subdivision.
