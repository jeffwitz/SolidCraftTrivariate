# Near-equal free displacement budgets

Keep the original C⁰ h2 tutorial result (21,912 free displacement
coefficients) and the equal-grid comparison. Before solving, select the
nearest uniform integer subdivision predicted by the three known selective
dimensions. The tensor interior has leading scalar count 13 n³. Interpolating
the remaining quadratic from n = 1, 2, 4 gives 45 n² + 48 n + 16.
Thus n = 6, 7, 8 predict 14,196, 21,048 and 29,808 free vector coefficients.
Use n = 7 and check the actual count within 5% of the target. This
interpolation guides the choice for this example only.

Use the same five volumes, material, supports, load and automatic order 8
rule. Only raise the temporary cell limit to 8192 for 4459 cells.
Keep the residual and displacement jump limits in pocket-auto-protocol.
Record any failure. Compare against the same independent FEM, including
energy, interparent traction, fixed probe and all three fields on the
existing section grid. No nested-space energy inequality between different
partitions. No speed or universal accuracy claim.
