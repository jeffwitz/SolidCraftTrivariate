# Local refinement of the independent tutorial FEM reference

Keep the geometry, material, clamp and top traction of pocket-traction-protocol.
Exploit the exact two mirror symmetries with normal displacement fixed on
each symmetry plane. Check against the retained full FEM and the independent
CAD volume and top area. Use affine tetrahedra and quadratic displacements.
Keep the remote target at 0.65 mm. Target the wall at 0.12, 0.08, 0.055,
0.04, 0.03 mm in sequence. Grade more tightly around both circular edges.
Stop once two successive changes meet each reported criterion, or after
the last level. Preserve failures and report the scope of any remaining drift.

Check relative linear residual below 1e-8, reaction balance below 1e-6,
volume and loaded area within 0.1% of the analytic solid. Require consecutive
relative changes below 0.1% separately for strain energy and mean loaded
displacement. For the fixed probe at (4,3,2.7) require below 1%. On the
original physical section use all common material samples within 2 mm of
the axis and z >= 3.4 mm. Require relative discrete L2 change of von Mises
below 2%, and 95th absolute percentile below 0.02 MPa. Report the maximum
separately without declaring pointwise convergence at the reentrant corner.
No absolute error guarantee. Retain the original IGA fields for comparison.
