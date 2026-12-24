# Follow-up frozen after the primary load screen

The original 10% tensor gate failed on the diameter case above the bore.
Keep this [miss](base/gates.csv) in the primary result. This additional
test asks whether one local change removes it under the same checks.
Both cases have been seen. There is no fresh holdout for this follow-up.

Use the same bodies, loads, formulation, axial grading, STEP references,
quadrature, points and tolerances as the [primary protocol](protocol.md).
On both cases and each original n=2,3,4 planar grid mark the elements
touching a height change on either side or a through wall. Include their
immediate face neighbors once. Bisect each marked planar element in both
directions exactly once in the analysis mesh. No global subdivision or
closure pass. Do not select by probe position or stress. Keep the same
upper and lower axial grids. Check that the selected set is a proper
subset and that the planar count increases by exactly three per mark.

Repeat order 12 at n=4. Record all 27 checks per case as before. Compare
order 8 at n=4 with the primary work and degree-of-freedom count. Report
any remaining miss. Do not replace the first screen or tune thresholds.
